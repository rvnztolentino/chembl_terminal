//! SQLite cache: one successful online run makes the compound available
//! offline.
//!
//! The cache stores what ChEMBL actually returned, plus when it was fetched
//! and which ChEMBL release it came from, so every reply can say where its
//! numbers are from and how old they are. Nothing is ever synthesised here.

use std::path::{Path, PathBuf};
use std::time::Duration;

use rusqlite::{Connection, OptionalExtension, Transaction, params};
use thiserror::Error;

use crate::uniprot::ProteinEntry;
use crate::util::now_unix;
use chembl_api::{
    ActivityQuery, ActivityRecord, AssayInfo, AssayType, Compound, CompoundProperties,
    DEFAULT_BASE_URL, Relation, TargetDetail, TargetProtein, TargetRef, TargetSummary,
    canonical_standard_type,
};

/// Bumped whenever the table layout changes; an older file is rebuilt.
const SCHEMA_VERSION: i64 = 6;

#[derive(Debug, Error)]
pub enum CacheError {
    #[error("cache database error: {0}")]
    Sqlite(#[from] rusqlite::Error),

    #[error("could not create the cache directory {path}: {source}")]
    CreateDir {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("no cache directory could be determined; pass --cache-path")]
    NoCacheDir,
}

/// Where a compound's activity rows came from and when.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FetchStamp {
    pub fetched_at: i64,
    pub chembl_release: Option<String>,
    pub total_count: Option<i64>,
    pub stored_records: i64,
    /// False when `--max-records` cut the walk short.
    pub complete: bool,
}

impl FetchStamp {
    pub fn age_seconds(&self) -> i64 {
        (now_unix() - self.fetched_at).max(0)
    }

    /// Whether this fetch answers a request for up to `max_records`: it is
    /// complete, or it was cut short no earlier than the request would be.
    pub fn holds_enough(&self, max_records: usize) -> bool {
        self.complete
            || usize::try_from(self.stored_records).is_ok_and(|stored| stored >= max_records)
    }

    pub fn is_fresh(&self, max_age: Duration) -> bool {
        self.age_seconds() <= max_age.as_secs() as i64
    }
}

/// One cached fetch: the records it stored, and nothing else.
#[derive(Debug, Clone)]
pub struct CachedFetch {
    /// The measurement types that were asked for; see [`type_set_key`].
    pub type_set: String,
    pub stamp: FetchStamp,
    pub records: Vec<ActivityRecord>,
}

/// A cached compound with its own timestamp.
#[derive(Debug, Clone)]
pub struct CachedCompound {
    pub compound: Compound,
    pub fetched_at: i64,
    pub chembl_release: Option<String>,
}

impl CachedCompound {
    pub fn is_fresh(&self, max_age: Duration) -> bool {
        now_unix() - self.fetched_at <= max_age.as_secs() as i64
    }
}

/// The on-disk cache.
pub struct Cache {
    conn: Connection,
    path: PathBuf,
}

impl Cache {
    /// Open (and migrate) the cache at `path`, creating parent directories.
    pub fn open(path: &Path) -> Result<Self, CacheError> {
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
            && !parent.exists()
        {
            std::fs::create_dir_all(parent).map_err(|source| CacheError::CreateDir {
                path: parent.to_path_buf(),
                source,
            })?;
            restrict_permissions(parent);
        }

        let conn = Connection::open(path)?;
        let cache = Self {
            conn,
            path: path.to_path_buf(),
        };
        cache.prepare()?;
        Ok(cache)
    }

    /// An in-memory cache, for tests.
    pub fn open_in_memory() -> Result<Self, CacheError> {
        let conn = Connection::open_in_memory()?;
        let cache = Self {
            conn,
            path: PathBuf::from(":memory:"),
        };
        cache.prepare()?;
        Ok(cache)
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    fn prepare(&self) -> Result<(), CacheError> {
        self.conn.busy_timeout(Duration::from_secs(10))?;
        self.conn.execute_batch(
            "PRAGMA journal_mode = WAL;
             PRAGMA synchronous = NORMAL;
             PRAGMA foreign_keys = ON;",
        )?;

        let version: i64 = self
            .conn
            .query_row("PRAGMA user_version", [], |row| row.get(0))
            .unwrap_or(0);

        if version != 0 && version != SCHEMA_VERSION {
            // An older layout: drop it rather than guess how to migrate.
            self.conn.execute_batch(
                "DROP TABLE IF EXISTS activity;
                 DROP TABLE IF EXISTS activity_fetch;
                 DROP TABLE IF EXISTS compound;
                 DROP TABLE IF EXISTS compound_alias;
                 DROP TABLE IF EXISTS target_detail;
                 DROP TABLE IF EXISTS target_protein;
                 DROP TABLE IF EXISTS protein;
                 DROP TABLE IF EXISTS assay;",
            )?;
        }

        self.conn.execute_batch(
            "CREATE TABLE IF NOT EXISTS compound (
                 chembl_id        TEXT PRIMARY KEY,
                 pref_name        TEXT,
                 molecule_type    TEXT,
                 max_phase        REAL,
                 parent_chembl_id TEXT,
                 canonical_smiles TEXT,
                 properties_json  TEXT NOT NULL,
                 chembl_release   TEXT,
                 fetched_at       INTEGER NOT NULL
             );
             CREATE TABLE IF NOT EXISTS compound_alias (
                 query_key   TEXT PRIMARY KEY,
                 chembl_id   TEXT NOT NULL,
                 -- JSON array of the other compounds the search matched.
                 other_ids   TEXT NOT NULL,
                 fetched_at  INTEGER NOT NULL
             );
             -- Each fetch owns its rows: replacing one deletes them with it, and
             -- AUTOINCREMENT never hands an old ID to a new fetch.
             CREATE TABLE IF NOT EXISTS activity_fetch (
                 fetch_id           INTEGER PRIMARY KEY AUTOINCREMENT,
                 molecule_chembl_id TEXT NOT NULL,
                 type_set           TEXT NOT NULL,
                 fetched_at         INTEGER NOT NULL,
                 chembl_release     TEXT,
                 total_count        INTEGER,
                 stored_records     INTEGER NOT NULL,
                 complete           INTEGER NOT NULL,
                 UNIQUE (molecule_chembl_id, type_set)
             );
             CREATE TABLE IF NOT EXISTS activity (
                 fetch_id                  INTEGER NOT NULL
                     REFERENCES activity_fetch (fetch_id) ON DELETE CASCADE,
                 activity_id               INTEGER NOT NULL,
                 molecule_chembl_id        TEXT NOT NULL,
                 parent_molecule_chembl_id TEXT,
                 assay_chembl_id           TEXT,
                 assay_type                TEXT NOT NULL,
                 assay_variant_mutation    TEXT,
                 assay_variant_accession   TEXT,
                 target_chembl_id          TEXT NOT NULL,
                 target_pref_name          TEXT,
                 target_organism           TEXT,
                 standard_type             TEXT NOT NULL,
                 standard_relation         TEXT,
                 standard_value            REAL,
                 standard_units            TEXT,
                 standard_upper_value      REAL,
                 standard_text_value       TEXT,
                 pchembl_value             REAL,
                 data_validity_comment     TEXT,
                 potential_duplicate       INTEGER NOT NULL DEFAULT 0,
                 activity_comment          TEXT,
                 document_chembl_id        TEXT,
                 document_year             INTEGER,
                 PRIMARY KEY (fetch_id, activity_id)
             );
             CREATE TABLE IF NOT EXISTS target_detail (
                 target_chembl_id TEXT PRIMARY KEY,
                 pref_name        TEXT,
                 organism         TEXT,
                 target_type      TEXT,
                 -- 0 for a row from the bulk type lookup, which does not ask
                 -- for target_components, so the protein screen knows it
                 -- still has to fetch them.
                 components_known INTEGER NOT NULL DEFAULT 0,
                 fetched_at       INTEGER NOT NULL
             );
             CREATE TABLE IF NOT EXISTS target_protein (
                 target_chembl_id TEXT NOT NULL,
                 accession        TEXT NOT NULL,
                 description      TEXT,
                 relationship     TEXT,
                 ordinal          INTEGER NOT NULL,
                 PRIMARY KEY (target_chembl_id, accession)
             );
             CREATE TABLE IF NOT EXISTS assay (
                 assay_chembl_id        TEXT PRIMARY KEY,
                 confidence_score       INTEGER,
                 confidence_description TEXT,
                 bao_label              TEXT,
                 fetched_at             INTEGER NOT NULL
             );
             CREATE TABLE IF NOT EXISTS protein (
                 accession       TEXT PRIMARY KEY,
                 gene            TEXT,
                 name            TEXT,
                 organism        TEXT,
                 reviewed        INTEGER NOT NULL,
                 function        TEXT,
                 sequence        TEXT NOT NULL,
                 uniprot_release TEXT,
                 fetched_at      INTEGER NOT NULL
             );",
        )?;
        self.conn
            .pragma_update(None, "user_version", SCHEMA_VERSION)?;
        Ok(())
    }

    // ---------------------------------------------------------------- compounds

    pub fn put_compound(
        &self,
        compound: &Compound,
        chembl_release: Option<&str>,
    ) -> Result<(), CacheError> {
        insert_compound(&self.conn, compound, chembl_release)
    }

    /// Remember what a search term resolved to, and every other compound it
    /// matched, so that a cached answer can say the term was ambiguous too.
    pub fn put_search(
        &mut self,
        query: &str,
        chosen: &Compound,
        others: &[Compound],
    ) -> Result<(), CacheError> {
        let other_ids: Vec<&str> = others.iter().map(|c| c.chembl_id.as_str()).collect();
        let other_ids = serde_json::to_string(&other_ids).unwrap_or_else(|_| "[]".to_string());
        let tx = self.conn.transaction()?;
        for compound in std::iter::once(chosen).chain(others) {
            insert_compound(&tx, compound, None)?;
        }
        tx.execute(
            "INSERT INTO compound_alias (query_key, chembl_id, other_ids, fetched_at)
             VALUES (?1, ?2, ?3, ?4)
             ON CONFLICT(query_key) DO UPDATE SET
                 chembl_id = excluded.chembl_id,
                 other_ids = excluded.other_ids,
                 fetched_at = excluded.fetched_at",
            params![alias_key(query), chosen.chembl_id, other_ids, now_unix()],
        )?;
        tx.commit()?;
        Ok(())
    }

    /// What an earlier search for `query` resolved to, and the other compounds
    /// it matched.
    pub fn find_search(
        &self,
        query: &str,
    ) -> Result<Option<(CachedCompound, Vec<Compound>)>, CacheError> {
        let row = self
            .conn
            .query_row(
                "SELECT chembl_id, other_ids FROM compound_alias WHERE query_key = ?1",
                params![alias_key(query)],
                |row| Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?)),
            )
            .optional()?;
        let Some((chosen, other_ids)) = row else {
            return Ok(None);
        };
        let Some(chosen) = self.get_compound(&chosen)? else {
            return Ok(None);
        };
        let other_ids: Vec<String> = serde_json::from_str(&other_ids).unwrap_or_default();
        let mut others = Vec::with_capacity(other_ids.len());
        for id in other_ids {
            others.extend(self.get_compound(&id)?.map(|cached| cached.compound));
        }
        Ok(Some((chosen, others)))
    }

    pub fn get_compound(&self, chembl_id: &str) -> Result<Option<CachedCompound>, CacheError> {
        let row = self
            .conn
            .query_row(
                "SELECT chembl_id, pref_name, molecule_type, max_phase, parent_chembl_id,
                        properties_json, chembl_release, fetched_at, canonical_smiles
                 FROM compound WHERE chembl_id = ?1",
                params![chembl_id],
                |row| {
                    let properties_json: String = row.get(5)?;
                    let mut compound = Compound::new(row.get::<_, String>(0)?);
                    compound.pref_name = row.get(1)?;
                    compound.molecule_type = row.get(2)?;
                    compound.max_phase = row.get(3)?;
                    compound.parent_chembl_id = row.get(4)?;
                    compound.canonical_smiles = row.get(8)?;
                    compound.properties =
                        serde_json::from_str::<CompoundProperties>(&properties_json)
                            .unwrap_or_default();
                    Ok(CachedCompound {
                        compound,
                        chembl_release: row.get(6)?,
                        fetched_at: row.get(7)?,
                    })
                },
            )
            .optional()?;
        Ok(row)
    }

    /// Every cached compound with this ChEMBL preferred name, ignoring case.
    ///
    /// This lets an offline run answer `chembl imatinib` after an online run
    /// that asked for `CHEMBL941`: the name is the one ChEMBL itself
    /// returned, not a guess.
    pub fn find_by_pref_name(&self, name: &str) -> Result<Vec<CachedCompound>, CacheError> {
        let mut stmt = self.conn.prepare(
            "SELECT chembl_id FROM compound WHERE pref_name = ?1 COLLATE NOCASE
             ORDER BY chembl_id",
        )?;
        let ids = stmt
            .query_map(params![name.trim()], |row| row.get::<_, String>(0))?
            .collect::<Result<Vec<String>, _>>()?;
        let mut found = Vec::with_capacity(ids.len());
        for id in ids {
            found.extend(self.get_compound(&id)?);
        }
        Ok(found)
    }

    /// Store what the bulk lookup says about several targets: the type, but
    /// not the proteins behind them.
    ///
    /// A row already holding the proteins keeps them, so this never costs the
    /// protein screen a second fetch.
    pub fn put_target_types(&mut self, targets: &[TargetSummary]) -> Result<(), CacheError> {
        let fetched_at = now_unix();
        let tx: Transaction<'_> = self.conn.transaction()?;
        {
            let mut stmt = tx.prepare(
                "INSERT INTO target_detail
                     (target_chembl_id, pref_name, organism, target_type, components_known,
                      fetched_at)
                 VALUES (?1, ?2, ?3, ?4, 0, ?5)
                 ON CONFLICT(target_chembl_id) DO UPDATE SET
                     pref_name = excluded.pref_name,
                     organism = excluded.organism,
                     target_type = excluded.target_type,
                     fetched_at = excluded.fetched_at",
            )?;
            for summary in targets {
                stmt.execute(params![
                    summary.target.chembl_id,
                    summary.target.pref_name,
                    summary.target.organism,
                    summary.target_type,
                    fetched_at,
                ])?;
            }
        }
        tx.commit()?;
        Ok(())
    }

    /// ChEMBL's `target_type` for each of `chembl_ids` the cache holds.
    ///
    /// A target's type does not change the way a measurement count does, so
    /// this ignores the cache age: once fetched, it is reused.
    pub fn get_target_types(
        &self,
        chembl_ids: &[String],
    ) -> Result<Vec<(String, Option<String>)>, CacheError> {
        let mut stmt = self
            .conn
            .prepare("SELECT target_type FROM target_detail WHERE target_chembl_id = ?1")?;
        let mut found = Vec::new();
        for id in chembl_ids {
            let kind = stmt
                .query_row(params![id], |row| row.get::<_, Option<String>>(0))
                .optional()?;
            if let Some(kind) = kind {
                found.push((id.clone(), kind));
            }
        }
        Ok(found)
    }

    // -------------------------------------------------------------------- assays

    pub fn put_assays(&mut self, assays: &[AssayInfo]) -> Result<(), CacheError> {
        let fetched_at = now_unix();
        let tx: Transaction<'_> = self.conn.transaction()?;
        {
            let mut stmt = tx.prepare(
                "INSERT OR REPLACE INTO assay
                     (assay_chembl_id, confidence_score, confidence_description, bao_label,
                      fetched_at)
                 VALUES (?1, ?2, ?3, ?4, ?5)",
            )?;
            for assay in assays {
                stmt.execute(params![
                    assay.assay_chembl_id,
                    assay.confidence_score,
                    assay.confidence_description,
                    assay.bao_label,
                    fetched_at,
                ])?;
            }
        }
        tx.commit()?;
        Ok(())
    }

    /// What the cache holds about these assays. Like the target types, an
    /// assay's confidence score is not refetched once known.
    pub fn get_assays(&self, chembl_ids: &[String]) -> Result<Vec<AssayInfo>, CacheError> {
        let mut stmt = self.conn.prepare(
            "SELECT assay_chembl_id, confidence_score, confidence_description, bao_label
             FROM assay WHERE assay_chembl_id = ?1",
        )?;
        let mut found = Vec::new();
        for id in chembl_ids {
            let assay = stmt
                .query_row(params![id], |row| {
                    Ok(AssayInfo::new(
                        row.get::<_, String>(0)?,
                        row.get(1)?,
                        row.get(2)?,
                        row.get(3)?,
                    ))
                })
                .optional()?;
            found.extend(assay);
        }
        Ok(found)
    }

    // --------------------------------------------------------------- activities

    /// Store a fetch, replacing the earlier one of the same molecule and type
    /// set. Fetches of other type sets are left alone.
    ///
    /// `molecule_chembl_id` is the ID that was queried. Each record keeps its
    /// own, which differs when a salt form was tested.
    pub fn put_activities(
        &mut self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
        records: &[ActivityRecord],
        total_count: Option<i64>,
        complete: bool,
        chembl_release: Option<&str>,
    ) -> Result<(), CacheError> {
        let tx: Transaction<'_> = self.conn.transaction()?;
        {
            // The earlier fetch goes with all of its rows, so a record ChEMBL
            // has withdrawn does not linger in the cache.
            let type_set = type_set_key(query);
            tx.execute(
                "DELETE FROM activity_fetch WHERE molecule_chembl_id = ?1 AND type_set = ?2",
                params![molecule_chembl_id, type_set],
            )?;
            tx.execute(
                "INSERT INTO activity_fetch
                     (molecule_chembl_id, type_set, fetched_at, chembl_release, total_count,
                      stored_records, complete)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7)",
                params![
                    molecule_chembl_id,
                    type_set,
                    now_unix(),
                    chembl_release,
                    total_count,
                    records.len() as i64,
                    i64::from(complete),
                ],
            )?;
            let fetch_id = tx.last_insert_rowid();

            let mut stmt = tx.prepare(
                "INSERT OR REPLACE INTO activity (
                     activity_id, molecule_chembl_id, parent_molecule_chembl_id, assay_chembl_id,
                     assay_type, assay_variant_mutation, target_chembl_id, target_pref_name,
                     target_organism, standard_type, standard_relation, standard_value,
                     standard_units, standard_upper_value, standard_text_value, pchembl_value,
                     data_validity_comment, potential_duplicate, activity_comment,
                     document_chembl_id, document_year, assay_variant_accession, fetch_id
                 ) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12, ?13, ?14, ?15,
                           ?16, ?17, ?18, ?19, ?20, ?21, ?22, ?23)",
            )?;
            for record in records {
                stmt.execute(params![
                    record.activity_id,
                    record.molecule_chembl_id,
                    record.parent_molecule_chembl_id,
                    record.assay_chembl_id,
                    record.assay_type.code(),
                    record.assay_variant_mutation,
                    record.target.chembl_id,
                    record.target.pref_name,
                    record.target.organism,
                    record.standard_type,
                    relation_to_sql(&record.relation),
                    record.value,
                    record.units,
                    record.upper_value,
                    record.text_value,
                    record.pchembl_value,
                    record.data_validity_comment,
                    i64::from(record.potential_duplicate),
                    record.activity_comment,
                    record.document_chembl_id,
                    record.document_year,
                    record.assay_variant_accession,
                    fetch_id,
                ])?;
            }
        }
        tx.commit()?;
        Ok(())
    }

    /// The type set and stamp of the cached fetch that best answers `query`;
    /// see [`Self::read_fetch`].
    pub fn covering_stamp(
        &self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
    ) -> Result<Option<(String, FetchStamp)>, CacheError> {
        let found = self.covering_fetch(molecule_chembl_id, query)?;
        Ok(found.map(|(_, type_set, stamp)| (type_set, stamp)))
    }

    /// Read the cached fetch that best answers `query`, with its records.
    ///
    /// A fetch of the same measurement types answers it, and so does a
    /// complete fetch of a *broader* set: the extra records are then filtered
    /// out locally and counted, so nothing is hidden. A narrower fetch never
    /// does. Of those holding enough (see [`FetchStamp::holds_enough`]) the
    /// newest wins; failing that, a partial fetch of the same types.
    pub fn read_fetch(
        &self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
    ) -> Result<Option<CachedFetch>, CacheError> {
        // One transaction, so another run cannot replace the fetch between
        // reading its stamp and reading its rows.
        let snapshot = self.conn.unchecked_transaction()?;
        let found = match self.covering_fetch(molecule_chembl_id, query)? {
            Some((fetch_id, type_set, stamp)) => Some(CachedFetch {
                records: self.fetch_records(fetch_id)?,
                type_set,
                stamp,
            }),
            None => None,
        };
        snapshot.finish()?;
        Ok(found)
    }

    fn covering_fetch(
        &self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
    ) -> Result<Option<(i64, String, FetchStamp)>, CacheError> {
        let wanted = type_set_key(query);
        let mut stmt = self.conn.prepare(
            "SELECT fetch_id, type_set, fetched_at, chembl_release, total_count, stored_records,
                    complete
             FROM activity_fetch WHERE molecule_chembl_id = ?1",
        )?;
        let rows = stmt.query_map(params![molecule_chembl_id], |row| {
            Ok((
                row.get::<_, i64>(0)?,
                row.get::<_, String>(1)?,
                FetchStamp {
                    fetched_at: row.get(2)?,
                    chembl_release: row.get(3)?,
                    total_count: row.get(4)?,
                    stored_records: row.get(5)?,
                    complete: row.get::<_, i64>(6)? != 0,
                },
            ))
        })?;

        // Ranked by: holds enough, then newest, then the types asked for.
        let mut best = None;
        let mut best_rank = None;
        for row in rows {
            let (fetch_id, type_set, stamp) = row?;
            let exact = type_set == wanted;
            if !exact && !(stamp.complete && type_set_covers(&type_set, &wanted)) {
                continue;
            }
            let rank = Some((
                stamp.holds_enough(query.max_records),
                stamp.fetched_at,
                exact,
            ));
            if rank > best_rank {
                best_rank = rank;
                best = Some((fetch_id, type_set, stamp));
            }
        }
        Ok(best)
    }

    fn fetch_records(&self, fetch_id: i64) -> Result<Vec<ActivityRecord>, CacheError> {
        let mut stmt = self.conn.prepare(
            "SELECT activity_id, molecule_chembl_id, parent_molecule_chembl_id, assay_chembl_id,
                    assay_type, assay_variant_mutation, target_chembl_id, target_pref_name,
                    target_organism, standard_type, standard_relation, standard_value,
                    standard_units, standard_upper_value, standard_text_value, pchembl_value,
                    data_validity_comment, potential_duplicate, activity_comment,
                    document_chembl_id, document_year, assay_variant_accession
             FROM activity WHERE fetch_id = ?1 ORDER BY activity_id",
        )?;
        let rows = stmt.query_map(params![fetch_id], |row| {
            let relation: Option<String> = row.get(10)?;
            let mut target = TargetRef::new(row.get::<_, String>(6)?);
            target.pref_name = row.get(7)?;
            target.organism = row.get(8)?;
            // The compiler does not notice a field left out here;
            // `every_field_of_a_record_survives_the_cache` does.
            let mut record = ActivityRecord::new(
                row.get(0)?,
                row.get::<_, String>(1)?,
                target,
                row.get::<_, String>(9)?,
            );
            record.parent_molecule_chembl_id = row.get(2)?;
            record.assay_chembl_id = row.get(3)?;
            record.assay_type = AssayType::from_code(&row.get::<_, String>(4)?);
            record.assay_variant_mutation = row.get(5)?;
            record.assay_variant_accession = row.get(21)?;
            record.relation = Relation::parse(relation.as_deref());
            record.value = row.get(11)?;
            record.units = row.get(12)?;
            record.upper_value = row.get(13)?;
            record.text_value = row.get(14)?;
            record.pchembl_value = row.get(15)?;
            record.data_validity_comment = row.get(16)?;
            record.potential_duplicate = row.get::<_, i64>(17)? != 0;
            record.activity_comment = row.get(18)?;
            record.document_chembl_id = row.get(19)?;
            record.document_year = row.get(20)?;
            Ok(record)
        })?;

        let mut records = Vec::new();
        for row in rows {
            records.push(row?);
        }
        Ok(records)
    }

    // ------------------------------------------------------------- proteins

    /// Store a target with the proteins ChEMBL names for it.
    pub fn put_target_detail(&mut self, detail: &TargetDetail) -> Result<(), CacheError> {
        let fetched_at = now_unix();
        let tx: Transaction<'_> = self.conn.transaction()?;
        {
            tx.execute(
                "INSERT INTO target_detail
                     (target_chembl_id, pref_name, organism, target_type, components_known,
                      fetched_at)
                 VALUES (?1, ?2, ?3, ?4, 1, ?5)
                 ON CONFLICT(target_chembl_id) DO UPDATE SET
                     pref_name = excluded.pref_name,
                     organism = excluded.organism,
                     target_type = excluded.target_type,
                     components_known = 1,
                     fetched_at = excluded.fetched_at",
                params![
                    detail.target.chembl_id,
                    detail.target.pref_name,
                    detail.target.organism,
                    detail.target_type,
                    fetched_at,
                ],
            )?;
            // Replaced wholesale, so a component ChEMBL has dropped does not
            // linger beside the current ones.
            tx.execute(
                "DELETE FROM target_protein WHERE target_chembl_id = ?1",
                params![detail.target.chembl_id],
            )?;
            let mut stmt = tx.prepare(
                "INSERT OR REPLACE INTO target_protein
                     (target_chembl_id, accession, description, relationship, ordinal)
                 VALUES (?1, ?2, ?3, ?4, ?5)",
            )?;
            for (ordinal, protein) in detail.proteins.iter().enumerate() {
                stmt.execute(params![
                    detail.target.chembl_id,
                    protein.accession,
                    protein.description,
                    protein.relationship,
                    ordinal as i64,
                ])?;
            }
        }
        tx.commit()?;
        Ok(())
    }

    /// Read a cached target and its proteins, with when it was fetched.
    pub fn get_target_detail(
        &self,
        target_chembl_id: &str,
    ) -> Result<Option<(TargetDetail, i64)>, CacheError> {
        let row = self
            .conn
            .query_row(
                "SELECT pref_name, organism, target_type, fetched_at
                 FROM target_detail
                 WHERE target_chembl_id = ?1 AND components_known = 1",
                params![target_chembl_id],
                |row| {
                    Ok((
                        row.get::<_, Option<String>>(0)?,
                        row.get::<_, Option<String>>(1)?,
                        row.get::<_, Option<String>>(2)?,
                        row.get::<_, i64>(3)?,
                    ))
                },
            )
            .optional()?;
        let Some((pref_name, organism, target_type, fetched_at)) = row else {
            return Ok(None);
        };

        let mut stmt = self.conn.prepare(
            "SELECT accession, description, relationship
             FROM target_protein WHERE target_chembl_id = ?1 ORDER BY ordinal",
        )?;
        let rows = stmt.query_map(params![target_chembl_id], |row| {
            let mut protein = TargetProtein::new(row.get::<_, String>(0)?);
            protein.description = row.get(1)?;
            protein.relationship = row.get(2)?;
            Ok(protein)
        })?;
        let mut proteins = Vec::new();
        for protein in rows {
            proteins.push(protein?);
        }

        let mut target = TargetRef::new(target_chembl_id);
        target.pref_name = pref_name;
        target.organism = organism;
        let mut detail = TargetDetail::new(target);
        detail.target_type = target_type;
        detail.proteins = proteins;
        Ok(Some((detail, fetched_at)))
    }

    /// Store one protein sequence and description from UniProt.
    pub fn put_protein(&self, entry: &ProteinEntry) -> Result<(), CacheError> {
        self.conn.execute(
            "INSERT INTO protein
                 (accession, gene, name, organism, reviewed, function, sequence,
                  uniprot_release, fetched_at)
             VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9)
             ON CONFLICT(accession) DO UPDATE SET
                 gene = excluded.gene,
                 name = excluded.name,
                 organism = excluded.organism,
                 reviewed = excluded.reviewed,
                 function = excluded.function,
                 sequence = excluded.sequence,
                 uniprot_release = excluded.uniprot_release,
                 fetched_at = excluded.fetched_at",
            params![
                entry.accession,
                entry.gene,
                entry.name,
                entry.organism,
                i64::from(entry.reviewed),
                entry.function,
                entry.sequence,
                entry.release,
                now_unix(),
            ],
        )?;
        Ok(())
    }

    /// Read a cached protein, with when it was fetched.
    pub fn get_protein(&self, accession: &str) -> Result<Option<(ProteinEntry, i64)>, CacheError> {
        Ok(self
            .conn
            .query_row(
                "SELECT accession, gene, name, organism, reviewed, function, sequence,
                        uniprot_release, fetched_at
                 FROM protein WHERE accession = ?1",
                params![accession],
                |row| {
                    Ok((
                        ProteinEntry {
                            accession: row.get(0)?,
                            gene: row.get(1)?,
                            name: row.get(2)?,
                            organism: row.get(3)?,
                            reviewed: row.get::<_, i64>(4)? != 0,
                            function: row.get(5)?,
                            sequence: row.get(6)?,
                            release: row.get(7)?,
                        },
                        row.get::<_, i64>(8)?,
                    ))
                },
            )
            .optional()?)
    }

    /// Counts for `chembl cache status`.
    pub fn stats(&self) -> Result<CacheStats, CacheError> {
        let compounds: i64 = self
            .conn
            .query_row("SELECT COUNT(*) FROM compound", [], |row| row.get(0))?;
        let activities: i64 = self
            .conn
            .query_row("SELECT COUNT(*) FROM activity", [], |row| row.get(0))?;
        let fetches: i64 =
            self.conn
                .query_row("SELECT COUNT(*) FROM activity_fetch", [], |row| row.get(0))?;
        let proteins: i64 = self
            .conn
            .query_row("SELECT COUNT(*) FROM protein", [], |row| row.get(0))?;
        let newest: Option<i64> =
            self.conn
                .query_row("SELECT MAX(fetched_at) FROM activity_fetch", [], |row| {
                    row.get(0)
                })?;
        let oldest: Option<i64> =
            self.conn
                .query_row("SELECT MIN(fetched_at) FROM activity_fetch", [], |row| {
                    row.get(0)
                })?;
        Ok(CacheStats {
            compounds,
            activities,
            fetches,
            proteins,
            newest_fetch: newest,
            oldest_fetch: oldest,
        })
    }

    /// Every cached compound fetch, newest first.
    pub fn list_fetches(&self) -> Result<Vec<(String, String, FetchStamp)>, CacheError> {
        let mut stmt = self.conn.prepare(
            "SELECT f.molecule_chembl_id, f.type_set, f.fetched_at, f.chembl_release,
                    f.total_count, f.stored_records, f.complete
             FROM activity_fetch f ORDER BY f.fetched_at DESC",
        )?;
        let rows = stmt.query_map([], |row| {
            Ok((
                row.get::<_, String>(0)?,
                row.get::<_, String>(1)?,
                FetchStamp {
                    fetched_at: row.get(2)?,
                    chembl_release: row.get(3)?,
                    total_count: row.get(4)?,
                    stored_records: row.get(5)?,
                    complete: row.get::<_, i64>(6)? != 0,
                },
            ))
        })?;
        let mut out = Vec::new();
        for row in rows {
            out.push(row?);
        }
        Ok(out)
    }

    /// Empty every table (the file itself is kept).
    pub fn clear(&self) -> Result<(), CacheError> {
        self.conn.execute_batch(
            "DELETE FROM activity;
             DELETE FROM activity_fetch;
             DELETE FROM compound;
             DELETE FROM compound_alias;
             DELETE FROM target_detail;
             DELETE FROM target_protein;
             DELETE FROM protein;",
        )?;
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CacheStats {
    pub compounds: i64,
    pub activities: i64,
    pub fetches: i64,
    /// Protein sequences and descriptions held for the protein screen.
    pub proteins: i64,
    pub newest_fetch: Option<i64>,
    pub oldest_fetch: Option<i64>,
}

/// Default cache location: `$XDG_CACHE_HOME/chembl-terminal/chembl.sqlite3`,
/// or `~/.cache/chembl-terminal/chembl.sqlite3`.
///
/// Records from another `api_base`, such as a mirror or a test server, get a
/// file of their own, so they are never mistaken for ChEMBL's. A path set in
/// `CHEMBL_TERMINAL_CACHE` is used as it is.
pub fn default_cache_path(api_base: &str) -> Result<PathBuf, CacheError> {
    if let Some(explicit) = std::env::var_os("CHEMBL_TERMINAL_CACHE")
        && !explicit.is_empty()
    {
        return Ok(PathBuf::from(explicit));
    }
    let base = match std::env::var_os("XDG_CACHE_HOME").filter(|v| !v.is_empty()) {
        Some(dir) => PathBuf::from(dir),
        None => {
            let home = std::env::var_os("HOME").filter(|v| !v.is_empty());
            match home {
                Some(home) => PathBuf::from(home).join(".cache"),
                None => return Err(CacheError::NoCacheDir),
            }
        }
    };
    Ok(base.join("chembl-terminal").join(cache_file_name(api_base)))
}

/// `chembl.sqlite3` for ChEMBL itself. Any other base is named after its
/// address, made safe for a file name, plus a hash that keeps apart addresses
/// that then look alike.
fn cache_file_name(api_base: &str) -> String {
    if api_base == DEFAULT_BASE_URL {
        return "chembl.sqlite3".to_string();
    }
    let address: String = api_base
        .split_once("://")
        .map_or(api_base, |(_, rest)| rest)
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '-' })
        .take(60)
        .collect();
    // 64-bit FNV-1a: the standard hasher may change between Rust releases.
    let hash = api_base.bytes().fold(0xcbf2_9ce4_8422_2325_u64, |hash, b| {
        (hash ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    });
    format!("chembl-{address}-{hash:016x}.sqlite3")
}

fn insert_compound(
    conn: &Connection,
    compound: &Compound,
    chembl_release: Option<&str>,
) -> Result<(), CacheError> {
    let properties_json =
        serde_json::to_string(&compound.properties).unwrap_or_else(|_| "{}".to_string());
    conn.execute(
        "INSERT INTO compound
             (chembl_id, pref_name, molecule_type, max_phase, parent_chembl_id,
              properties_json, chembl_release, fetched_at, canonical_smiles)
         VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9)
         ON CONFLICT(chembl_id) DO UPDATE SET
             pref_name = excluded.pref_name,
             molecule_type = excluded.molecule_type,
             max_phase = excluded.max_phase,
             parent_chembl_id = excluded.parent_chembl_id,
             canonical_smiles = excluded.canonical_smiles,
             properties_json = excluded.properties_json,
             chembl_release = excluded.chembl_release,
             fetched_at = excluded.fetched_at",
        params![
            compound.chembl_id,
            compound.pref_name,
            compound.molecule_type,
            compound.max_phase,
            compound.parent_chembl_id,
            properties_json,
            chembl_release,
            now_unix(),
            compound.canonical_smiles,
        ],
    )?;
    Ok(())
}

/// Cache keys are case-insensitive, so `Imatinib` and `imatinib` share one.
fn alias_key(query: &str) -> String {
    query.trim().to_lowercase()
}

/// Names the set of measurement types a query asks ChEMBL for, so that fetches
/// of different sets are told apart.
///
/// Built from the spellings `chembl_api` sends, since ChEMBL answers `Ratio`
/// and `ratio` differently; `tests/cached_fetches.rs` checks they agree.
pub fn type_set_key(query: &ActivityQuery) -> String {
    let mut types: Vec<&str> = query
        .standard_types
        .iter()
        .map(|t| canonical_standard_type(t))
        .filter(|t| !t.is_empty())
        .collect();
    if types.is_empty() {
        return "ALL".to_string();
    }
    types.sort_unstable();
    types.dedup();
    types.join(",")
}

/// True when a stored measurement-type set contains everything `wanted` asks
/// for. `ALL` (an unfiltered fetch) covers every request.
fn type_set_covers(stored: &str, wanted: &str) -> bool {
    if stored == "ALL" {
        return true;
    }
    if wanted == "ALL" {
        return false;
    }
    let stored: Vec<&str> = stored.split(',').collect();
    wanted.split(',').all(|want| stored.contains(&want))
}

fn relation_to_sql(relation: &Relation) -> Option<String> {
    match relation {
        Relation::Unknown => None,
        other => Some(other.symbol().to_string()),
    }
}

/// Best-effort `0700` on the cache directory: the cache holds a record of
/// what the user looked up.
#[cfg(unix)]
fn restrict_permissions(path: &Path) {
    use std::os::unix::fs::PermissionsExt;
    let _ = std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o700));
}

#[cfg(not(unix))]
fn restrict_permissions(_path: &Path) {}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_record(id: i64, relation: &str, value: Option<f64>) -> ActivityRecord {
        let mut target = TargetRef::new("CHEMBL1862");
        target.pref_name = Some("Tyrosine-protein kinase ABL1".to_string());
        target.organism = Some("Homo sapiens".to_string());
        let mut record = ActivityRecord::new(id, "CHEMBL941", target, "IC50");
        record.parent_molecule_chembl_id = Some("CHEMBL941".to_string());
        record.assay_chembl_id = Some("CHEMBL846551".to_string());
        record.assay_type = AssayType::Binding;
        record.assay_variant_mutation = Some("T315I".to_string());
        record.assay_variant_accession = Some("P00519".to_string());
        record.relation = Relation::parse(Some(relation));
        record.value = value;
        record.units = Some("nM".to_string());
        record.pchembl_value = Some(7.4);
        record.potential_duplicate = true;
        record.document_chembl_id = Some("CHEMBL1144977".to_string());
        record.document_year = Some(2003);
        record
    }

    /// Every record cached for a compound under [`sample_query`].
    fn stored(cache: &Cache, chembl_id: &str) -> Vec<ActivityRecord> {
        cache
            .read_fetch(chembl_id, &sample_query())
            .expect("load")
            .expect("a fetch")
            .records
    }

    fn sample_query() -> ActivityQuery {
        ActivityQuery {
            standard_types: vec!["Ki".into(), "Kd".into(), "IC50".into(), "EC50".into()],
            max_records: 5000,
        }
    }

    /// Fails on a field that is null or `false`, so a field the client
    /// library gains has to be given a value here, and then has to survive.
    fn assert_every_field_is_set(value: &impl serde::Serialize) {
        let json = serde_json::to_value(value).expect("json");
        let mut left = vec![(String::new(), &json)];
        while let Some((path, value)) = left.pop() {
            match value {
                serde_json::Value::Object(fields) => {
                    left.extend(fields.iter().map(|(name, v)| (format!("{path}.{name}"), v)));
                }
                serde_json::Value::Array(items) => {
                    assert!(!items.is_empty(), "{path} is empty");
                    left.extend(items.iter().map(|v| (format!("{path}[]"), v)));
                }
                serde_json::Value::Null | serde_json::Value::Bool(false) => {
                    panic!("{path} is not set, so this test would not notice it being lost")
                }
                _ => {}
            }
        }
    }

    /// The library's types can gain fields without breaking this crate, so
    /// the compiler no longer says when the cache drops one.
    #[test]
    fn every_field_of_a_record_survives_the_cache() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let mut record = sample_record(1, ">", Some(40.0));
        record.parent_molecule_chembl_id = Some("CHEMBL942".to_string());
        record.upper_value = Some(50.0);
        record.text_value = Some("text".to_string());
        record.data_validity_comment = Some("Outside typical range".to_string());
        record.activity_comment = Some("Active".to_string());
        assert_every_field_is_set(&record);

        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                std::slice::from_ref(&record),
                Some(1),
                true,
                None,
            )
            .expect("store");
        assert_eq!(stored(&cache, "CHEMBL941"), [record]);
    }

    #[test]
    fn every_field_of_a_compound_survives_the_cache() {
        let cache = Cache::open_in_memory().expect("cache");
        let mut compound = Compound::new("CHEMBL1642");
        compound.pref_name = Some("IMATINIB MESYLATE".to_string());
        compound.molecule_type = Some("Small molecule".to_string());
        compound.max_phase = Some(4.0);
        compound.parent_chembl_id = Some("CHEMBL941".to_string());
        compound.canonical_smiles = Some("CS(=O)(=O)O.Cc1ccc(C)cc1".to_string());
        compound.properties.full_molformula = Some("C30H35N7O4S".to_string());
        compound.properties.full_mwt = Some(589.72);
        compound.properties.alogp = Some(4.59);
        compound.properties.psa = Some(86.28);
        compound.properties.hba = Some(7);
        compound.properties.hbd = Some(2);
        compound.properties.aromatic_rings = Some(4);
        compound.properties.num_ro5_violations = Some(1);
        assert_every_field_is_set(&compound);

        cache.put_compound(&compound, None).expect("store");
        let cached = cache
            .get_compound("CHEMBL1642")
            .expect("load")
            .expect("present");
        assert_eq!(cached.compound, compound);
    }

    #[test]
    fn every_field_of_a_target_survives_the_cache() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let mut protein = TargetProtein::new("P00519");
        protein.description = Some("Tyrosine-protein kinase ABL1".to_string());
        protein.relationship = Some("FUSION PROTEIN".to_string());
        let mut target = TargetRef::new("CHEMBL2096618");
        target.pref_name = Some("Bcr/Abl fusion protein".to_string());
        target.organism = Some("Homo sapiens".to_string());
        let mut detail = TargetDetail::new(target);
        detail.target_type = Some("CHIMERIC PROTEIN".to_string());
        detail.proteins = vec![protein];
        assert_every_field_is_set(&detail);

        cache.put_target_detail(&detail).expect("store");
        let (cached, _) = cache
            .get_target_detail("CHEMBL2096618")
            .expect("load")
            .expect("present");
        assert_eq!(cached, detail);
    }

    #[test]
    fn activities_round_trip_unchanged() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let records = vec![
            sample_record(1, "=", Some(40.0)),
            sample_record(2, ">", Some(10_000.0)),
            sample_record(3, "", None),
        ];
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &records,
                Some(2696),
                true,
                Some("ChEMBL_37"),
            )
            .expect("store");

        let loaded = stored(&cache, "CHEMBL941");
        assert_eq!(loaded, records, "cached rows must come back identical");

        let stamp = cache
            .covering_stamp("CHEMBL941", &sample_query())
            .expect("stamp")
            .expect("a stamp exists")
            .1;
        assert_eq!(stamp.total_count, Some(2696));
        assert_eq!(stamp.stored_records, 3);
        assert!(stamp.complete);
        assert_eq!(stamp.chembl_release.as_deref(), Some("ChEMBL_37"));
    }

    #[test]
    fn type_set_key_is_order_independent() {
        let a = ActivityQuery {
            standard_types: vec!["Ki".into(), "IC50".into()],
            max_records: 10,
        };
        let b = ActivityQuery {
            standard_types: vec!["ic50".into(), "ki".into()],
            max_records: 10,
        };
        assert_eq!(type_set_key(&a), type_set_key(&b));
        assert_eq!(type_set_key(&a), "IC50,Ki");
        assert_eq!(
            type_set_key(&ActivityQuery {
                standard_types: vec![],
                max_records: 1
            }),
            "ALL"
        );
    }

    #[test]
    fn type_set_key_keeps_the_case_of_types_it_does_not_know() {
        let key = |kind: &str| {
            type_set_key(&ActivityQuery {
                standard_types: vec![kind.into()],
                max_records: 1,
            })
        };
        assert_eq!(key(" potency "), "Potency");
        assert_eq!(key("Ratio"), "Ratio");
        assert_ne!(key("ratio"), key("Ratio"));
    }

    #[test]
    fn a_different_type_set_is_a_different_fetch() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &[sample_record(1, "=", Some(40.0))],
                Some(1),
                true,
                None,
            )
            .expect("store");

        let other = ActivityQuery {
            standard_types: vec![],
            max_records: 5000,
        };
        assert!(
            cache
                .covering_stamp("CHEMBL941", &other)
                .expect("stamp")
                .is_none(),
            "an all-types fetch must not be served from a four-type fetch"
        );
    }

    #[test]
    fn a_wider_cached_fetch_covers_a_narrower_request() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &[sample_record(1, "=", Some(40.0))],
                Some(1),
                true,
                None,
            )
            .expect("store");

        let narrower = ActivityQuery {
            standard_types: vec!["Ki".into()],
            max_records: 5_000,
        };
        let covering = cache
            .covering_stamp("CHEMBL941", &narrower)
            .expect("lookup")
            .expect("the wider fetch covers it");
        assert_eq!(covering.0, "EC50,IC50,Kd,Ki");

        // The reverse must not hold: a Ki-only fetch cannot answer a Ki+IC50
        // question.
        let mut narrow_cache = Cache::open_in_memory().expect("cache");
        narrow_cache
            .put_activities(
                "CHEMBL941",
                &narrower,
                &[sample_record(1, "=", Some(40.0))],
                Some(1),
                true,
                None,
            )
            .expect("store");
        assert!(
            narrow_cache
                .covering_stamp("CHEMBL941", &sample_query())
                .expect("lookup")
                .is_none()
        );
    }

    /// Store one record numbered `id` as the whole fetch for `types`.
    fn put(cache: &mut Cache, types: &[&str], id: i64, complete: bool) {
        cache
            .put_activities(
                "CHEMBL941",
                &types_query(types, 5_000),
                &[sample_record(id, "=", Some(40.0))],
                Some(1),
                complete,
                None,
            )
            .expect("store");
    }

    fn types_query(types: &[&str], max_records: usize) -> ActivityQuery {
        ActivityQuery {
            standard_types: types.iter().map(|t| t.to_string()).collect(),
            max_records,
        }
    }

    /// The IDs of the records that would answer a request.
    fn answer(cache: &Cache, types: &[&str], max_records: usize) -> Option<Vec<i64>> {
        cache
            .read_fetch("CHEMBL941", &types_query(types, max_records))
            .expect("lookup")
            .map(|fetch| fetch.records.iter().map(|r| r.activity_id).collect())
    }

    #[test]
    fn fetches_of_other_types_are_kept_side_by_side() {
        let mut cache = Cache::open_in_memory().expect("cache");
        put(&mut cache, &["Ki", "IC50"], 1, true);
        put(&mut cache, &["IC50", "Potency"], 2, true);
        assert_eq!(answer(&cache, &["Ki", "IC50"], 5_000), Some(vec![1]));
        assert_eq!(answer(&cache, &["IC50", "Potency"], 5_000), Some(vec![2]));

        // Fetching one again replaces its own rows and no others.
        put(&mut cache, &["Ki", "IC50"], 3, true);
        assert_eq!(answer(&cache, &["Ki", "IC50"], 5_000), Some(vec![3]));
        assert_eq!(answer(&cache, &["IC50", "Potency"], 5_000), Some(vec![2]));
        let stats = cache.stats().expect("stats");
        assert_eq!((stats.fetches, stats.activities), (2, 2));
    }

    #[test]
    fn a_request_is_answered_by_the_newest_fetch_that_holds_enough() {
        let mut cache = Cache::open_in_memory().expect("cache");
        put(&mut cache, &["Ki"], 1, true);
        put(&mut cache, &["Ki", "IC50"], 2, true);
        let age = |cache: &Cache, types: &str, seconds: i64| {
            cache
                .conn
                .execute(
                    "UPDATE activity_fetch SET fetched_at = ?1 WHERE type_set = ?2",
                    params![now_unix() - seconds, types],
                )
                .expect("aged");
        };
        assert_eq!(answer(&cache, &["Ki"], 10), Some(vec![1]), "its own");
        age(&cache, "Ki", 100);
        assert_eq!(answer(&cache, &["Ki"], 10), Some(vec![2]), "a newer one");

        // Cut short at one record: enough for a request for one, not for ten.
        put(&mut cache, &["Ki"], 3, false);
        age(&cache, "IC50,Ki", 100);
        assert_eq!(answer(&cache, &["Ki"], 1), Some(vec![3]));
        assert_eq!(answer(&cache, &["Ki"], 10), Some(vec![2]));

        // On its own, a partial copy is still better than nothing.
        let mut partial = Cache::open_in_memory().expect("cache");
        put(&mut partial, &["Ki"], 4, false);
        assert_eq!(answer(&partial, &["Ki"], 10), Some(vec![4]));
    }

    #[test]
    fn every_api_base_but_chembls_own_gets_its_own_file() {
        assert_eq!(cache_file_name(DEFAULT_BASE_URL), "chembl.sqlite3");
        let names = [
            "http://localhost:8080",
            "http://localhost:8081",
            "https://example.org/a/b",
            "https://example.org/a_b",
        ]
        .map(cache_file_name);
        for (i, name) in names.iter().enumerate() {
            assert!(!names[..i].contains(name) && name != "chembl.sqlite3");
            assert!(
                name.chars()
                    .all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c)),
                "{name}"
            );
        }
    }

    #[test]
    fn a_record_reached_through_two_compounds_is_kept_for_both() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let salt_record = {
            let mut record = sample_record(1, "=", Some(40.0));
            record.molecule_chembl_id = "CHEMBL1642".to_string();
            record
        };
        for queried in ["CHEMBL941", "CHEMBL1642"] {
            cache
                .put_activities(
                    queried,
                    &sample_query(),
                    std::slice::from_ref(&salt_record),
                    Some(1),
                    true,
                    None,
                )
                .expect("store");
        }
        for queried in ["CHEMBL941", "CHEMBL1642"] {
            assert_eq!(
                stored(&cache, queried),
                std::slice::from_ref(&salt_record),
                "{queried}"
            );
        }
    }

    #[test]
    fn an_incomplete_fetch_never_covers_another_request() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &[sample_record(1, "=", Some(40.0))],
                Some(9_000),
                false,
                None,
            )
            .expect("store");
        let narrower = ActivityQuery {
            standard_types: vec!["Ki".into()],
            max_records: 5_000,
        };
        assert!(
            cache
                .covering_stamp("CHEMBL941", &narrower)
                .expect("lookup")
                .is_none(),
            "a truncated fetch must not be reused for a different question"
        );
    }

    #[test]
    fn refetching_replaces_rather_than_accumulates() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &[
                    sample_record(1, "=", Some(40.0)),
                    sample_record(2, "=", Some(50.0)),
                ],
                Some(2),
                true,
                None,
            )
            .expect("store");
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &[sample_record(1, "=", Some(41.0))],
                Some(1),
                true,
                None,
            )
            .expect("store");

        let loaded = stored(&cache, "CHEMBL941");
        assert_eq!(loaded.len(), 1);
        assert_eq!(loaded[0].value, Some(41.0));
    }

    #[test]
    fn a_cache_with_an_older_layout_is_rebuilt() {
        let dir = tempfile::tempdir().expect("temp dir");
        let path = dir.path().join("cache.sqlite3");
        let old = Connection::open(&path).expect("old cache");
        old.execute_batch(
            "CREATE TABLE activity (activity_id INTEGER PRIMARY KEY, molecule_chembl_id TEXT);
             INSERT INTO activity VALUES (1, 'CHEMBL941');
             PRAGMA user_version = 3;",
        )
        .expect("old layout");
        drop(old);

        let mut cache = Cache::open(&path).expect("reopened");
        assert_eq!(cache.stats().expect("stats").activities, 0);
        let records = [sample_record(1, "=", Some(40.0))];
        cache
            .put_activities("CHEMBL941", &sample_query(), &records, Some(1), true, None)
            .expect("store");
        assert_eq!(stored(&cache, "CHEMBL941"), records);
    }

    #[test]
    fn compounds_and_aliases_round_trip() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let mut compound = Compound::new("CHEMBL941");
        compound.pref_name = Some("IMATINIB".to_string());
        compound.molecule_type = Some("Small molecule".to_string());
        compound.max_phase = Some(4.0);
        compound.parent_chembl_id = Some("CHEMBL941".to_string());
        compound.properties.full_molformula = Some("C29H31N7O".to_string());
        compound.properties.full_mwt = Some(493.62);
        compound.properties.alogp = Some(4.59);
        let mut salt = compound.clone();
        salt.chembl_id = "CHEMBL1642".to_string();
        cache
            .put_search("Gleevec", &compound, std::slice::from_ref(&salt))
            .expect("store");

        let cached = cache
            .get_compound("CHEMBL941")
            .expect("load")
            .expect("present");
        assert_eq!(cached.compound, compound);
        let (found, others) = cache
            .find_search(" gleevec")
            .expect("search")
            .expect("the search is found, whatever its case");
        assert_eq!(found.compound, compound);
        assert_eq!(others, [salt]);
        assert!(cache.find_search("aspirin").expect("search").is_none());
    }

    #[test]
    fn freshness_is_measured_not_assumed() {
        let stamp = FetchStamp {
            fetched_at: now_unix() - 3_600,
            chembl_release: None,
            total_count: None,
            stored_records: 0,
            complete: true,
        };
        assert!(stamp.is_fresh(Duration::from_secs(7_200)));
        assert!(!stamp.is_fresh(Duration::from_secs(600)));
        assert!(stamp.age_seconds() >= 3_600);
    }

    #[test]
    fn clearing_empties_every_table() {
        let mut cache = Cache::open_in_memory().expect("cache");
        cache
            .put_activities(
                "CHEMBL941",
                &sample_query(),
                &[sample_record(1, "=", Some(40.0))],
                Some(1),
                true,
                None,
            )
            .expect("store");
        cache.clear().expect("clear");
        let stats = cache.stats().expect("stats");
        assert_eq!(stats.activities, 0);
        assert_eq!(stats.fetches, 0);
        assert_eq!(stats.compounds, 0);
    }
}
