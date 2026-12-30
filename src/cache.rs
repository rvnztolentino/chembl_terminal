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
use chembl_api::ActivityQuery;
use chembl_api::{
    ActivityRecord, AssayType, Compound, CompoundProperties, Relation, TargetDetail, TargetProtein,
    TargetRef,
};

/// Bumped whenever the table layout changes; an older file is rebuilt.
const SCHEMA_VERSION: i64 = 3;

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
                 DROP TABLE IF EXISTS protein;",
            )?;
        }

        self.conn.execute_batch(
            "CREATE TABLE IF NOT EXISTS compound (
                 chembl_id        TEXT PRIMARY KEY,
                 pref_name        TEXT,
                 molecule_type    TEXT,
                 max_phase        REAL,
                 parent_chembl_id TEXT,
                 properties_json  TEXT NOT NULL,
                 chembl_release   TEXT,
                 fetched_at       INTEGER NOT NULL
             );
             CREATE TABLE IF NOT EXISTS compound_alias (
                 query_key  TEXT PRIMARY KEY,
                 chembl_id  TEXT NOT NULL,
                 fetched_at INTEGER NOT NULL
             );
             CREATE TABLE IF NOT EXISTS activity (
                 queried_chembl_id         TEXT NOT NULL,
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
                 fetched_at                INTEGER NOT NULL,
                 PRIMARY KEY (queried_chembl_id, activity_id)
             );
             CREATE TABLE IF NOT EXISTS target_detail (
                 target_chembl_id TEXT PRIMARY KEY,
                 pref_name        TEXT,
                 organism         TEXT,
                 target_type      TEXT,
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
             );
             CREATE TABLE IF NOT EXISTS activity_fetch (
                 molecule_chembl_id TEXT NOT NULL,
                 type_set           TEXT NOT NULL,
                 fetched_at         INTEGER NOT NULL,
                 chembl_release     TEXT,
                 total_count        INTEGER,
                 stored_records     INTEGER NOT NULL,
                 complete           INTEGER NOT NULL,
                 PRIMARY KEY (molecule_chembl_id, type_set)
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
        let properties_json =
            serde_json::to_string(&compound.properties).unwrap_or_else(|_| "{}".to_string());
        self.conn.execute(
            "INSERT INTO compound
                 (chembl_id, pref_name, molecule_type, max_phase, parent_chembl_id,
                  properties_json, chembl_release, fetched_at)
             VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)
             ON CONFLICT(chembl_id) DO UPDATE SET
                 pref_name = excluded.pref_name,
                 molecule_type = excluded.molecule_type,
                 max_phase = excluded.max_phase,
                 parent_chembl_id = excluded.parent_chembl_id,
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
            ],
        )?;
        Ok(())
    }

    pub fn get_compound(&self, chembl_id: &str) -> Result<Option<CachedCompound>, CacheError> {
        let row = self
            .conn
            .query_row(
                "SELECT chembl_id, pref_name, molecule_type, max_phase, parent_chembl_id,
                        properties_json, chembl_release, fetched_at
                 FROM compound WHERE chembl_id = ?1",
                params![chembl_id],
                |row| {
                    let properties_json: String = row.get(5)?;
                    Ok(CachedCompound {
                        compound: Compound {
                            chembl_id: row.get(0)?,
                            pref_name: row.get(1)?,
                            molecule_type: row.get(2)?,
                            max_phase: row.get(3)?,
                            parent_chembl_id: row.get(4)?,
                            properties: serde_json::from_str::<CompoundProperties>(
                                &properties_json,
                            )
                            .unwrap_or_default(),
                        },
                        chembl_release: row.get(6)?,
                        fetched_at: row.get(7)?,
                    })
                },
            )
            .optional()?;
        Ok(row)
    }

    /// Find a cached compound by its ChEMBL preferred name, ignoring case.
    ///
    /// This lets an offline run answer `chembl imatinib` after an online run
    /// that asked for `CHEMBL941`: the name is the one ChEMBL itself
    /// returned, not a guess.
    pub fn find_by_pref_name(&self, name: &str) -> Result<Option<CachedCompound>, CacheError> {
        let id: Option<String> = self
            .conn
            .query_row(
                "SELECT chembl_id FROM compound
                 WHERE pref_name IS NOT NULL AND pref_name = ?1 COLLATE NOCASE
                 ORDER BY chembl_id LIMIT 1",
                params![name.trim()],
                |row| row.get(0),
            )
            .optional()?;
        match id {
            Some(id) => self.get_compound(&id),
            None => Ok(None),
        }
    }

    /// The cached compound a name stands for, either because it was searched
    /// before or because it is ChEMBL's own preferred name.
    pub fn find_by_name(&self, name: &str) -> Result<Option<CachedCompound>, CacheError> {
        if let Some(id) = self.resolve_alias(name)?
            && let Some(cached) = self.get_compound(&id)?
        {
            return Ok(Some(cached));
        }
        self.find_by_pref_name(name)
    }

    /// Remember that a search term resolved to a ChEMBL ID.
    pub fn put_alias(&self, query: &str, chembl_id: &str) -> Result<(), CacheError> {
        self.conn.execute(
            "INSERT INTO compound_alias (query_key, chembl_id, fetched_at)
             VALUES (?1, ?2, ?3)
             ON CONFLICT(query_key) DO UPDATE SET
                 chembl_id = excluded.chembl_id,
                 fetched_at = excluded.fetched_at",
            params![alias_key(query), chembl_id, now_unix()],
        )?;
        Ok(())
    }

    pub fn resolve_alias(&self, query: &str) -> Result<Option<String>, CacheError> {
        Ok(self
            .conn
            .query_row(
                "SELECT chembl_id FROM compound_alias WHERE query_key = ?1",
                params![alias_key(query)],
                |row| row.get::<_, String>(0),
            )
            .optional()?)
    }

    // --------------------------------------------------------------- activities

    /// Replace the cached activities for one molecule. A molecule has one
    /// cached fetch at a time, so this also drops one of another type set.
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
        let fetched_at = now_unix();
        let tx: Transaction<'_> = self.conn.transaction()?;
        {
            // Rows for this molecule are replaced wholesale, so a record ChEMBL
            // has withdrawn does not linger in the cache. Every stamp goes with
            // them: one left behind would vouch for rows that are gone.
            tx.execute(
                "DELETE FROM activity WHERE queried_chembl_id = ?1",
                params![molecule_chembl_id],
            )?;
            tx.execute(
                "DELETE FROM activity_fetch WHERE molecule_chembl_id = ?1",
                params![molecule_chembl_id],
            )?;

            let mut stmt = tx.prepare(
                "INSERT OR REPLACE INTO activity (
                     activity_id, molecule_chembl_id, parent_molecule_chembl_id, assay_chembl_id,
                     assay_type, assay_variant_mutation, target_chembl_id, target_pref_name,
                     target_organism, standard_type, standard_relation, standard_value,
                     standard_units, standard_upper_value, standard_text_value, pchembl_value,
                     data_validity_comment, potential_duplicate, activity_comment,
                     document_chembl_id, document_year, fetched_at, assay_variant_accession,
                     queried_chembl_id
                 ) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12, ?13, ?14, ?15,
                           ?16, ?17, ?18, ?19, ?20, ?21, ?22, ?23, ?24)",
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
                    fetched_at,
                    record.assay_variant_accession,
                    molecule_chembl_id,
                ])?;
            }

            tx.execute(
                "INSERT INTO activity_fetch
                     (molecule_chembl_id, type_set, fetched_at, chembl_release, total_count,
                      stored_records, complete)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7)",
                params![
                    molecule_chembl_id,
                    query.type_set_key(),
                    fetched_at,
                    chembl_release,
                    total_count,
                    records.len() as i64,
                    i64::from(complete),
                ],
            )?;
        }
        tx.commit()?;
        Ok(())
    }

    /// The stamp for a cached fetch, if there is one.
    pub fn activity_stamp(
        &self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
    ) -> Result<Option<FetchStamp>, CacheError> {
        Ok(self
            .conn
            .query_row(
                "SELECT fetched_at, chembl_release, total_count, stored_records, complete
                 FROM activity_fetch WHERE molecule_chembl_id = ?1 AND type_set = ?2",
                params![molecule_chembl_id, query.type_set_key()],
                |row| {
                    Ok(FetchStamp {
                        fetched_at: row.get(0)?,
                        chembl_release: row.get(1)?,
                        total_count: row.get(2)?,
                        stored_records: row.get(3)?,
                        complete: row.get::<_, i64>(4)? != 0,
                    })
                },
            )
            .optional()?)
    }

    /// Find a cached fetch that covers `query`.
    ///
    /// An exact match on the requested measurement types is preferred, even an
    /// incomplete one: see [`FetchStamp::holds_enough`]. Failing
    /// that, a complete fetch of a *broader* set covers a narrower request —
    /// the extra records are then filtered out locally and counted, so nothing
    /// is hidden. A narrower cached fetch never covers a broader request.
    pub fn covering_stamp(
        &self,
        molecule_chembl_id: &str,
        query: &ActivityQuery,
    ) -> Result<Option<(String, FetchStamp)>, CacheError> {
        let wanted = query.type_set_key();
        let mut best: Option<(String, FetchStamp)> = None;

        let mut stmt = self.conn.prepare(
            "SELECT type_set, fetched_at, chembl_release, total_count, stored_records, complete
             FROM activity_fetch WHERE molecule_chembl_id = ?1",
        )?;
        let rows = stmt.query_map(params![molecule_chembl_id], |row| {
            Ok((
                row.get::<_, String>(0)?,
                FetchStamp {
                    fetched_at: row.get(1)?,
                    chembl_release: row.get(2)?,
                    total_count: row.get(3)?,
                    stored_records: row.get(4)?,
                    complete: row.get::<_, i64>(5)? != 0,
                },
            ))
        })?;

        for row in rows {
            let (type_set, stamp) = row?;
            if type_set == wanted {
                return Ok(Some((type_set, stamp)));
            }
            if stamp.complete
                && type_set_covers(&type_set, &wanted)
                && best
                    .as_ref()
                    .is_none_or(|(_, current)| stamp.fetched_at > current.fetched_at)
            {
                best = Some((type_set, stamp));
            }
        }
        Ok(best)
    }

    /// Read the cached activities fetched for a queried ID, in every form.
    pub fn get_activities(
        &self,
        molecule_chembl_id: &str,
    ) -> Result<Vec<ActivityRecord>, CacheError> {
        let mut stmt = self.conn.prepare(
            "SELECT activity_id, molecule_chembl_id, parent_molecule_chembl_id, assay_chembl_id,
                    assay_type, assay_variant_mutation, target_chembl_id, target_pref_name,
                    target_organism, standard_type, standard_relation, standard_value,
                    standard_units, standard_upper_value, standard_text_value, pchembl_value,
                    data_validity_comment, potential_duplicate, activity_comment,
                    document_chembl_id, document_year, assay_variant_accession
             FROM activity WHERE queried_chembl_id = ?1 ORDER BY activity_id",
        )?;
        let rows = stmt.query_map(params![molecule_chembl_id], |row| {
            let relation: Option<String> = row.get(10)?;
            Ok(ActivityRecord {
                activity_id: row.get(0)?,
                molecule_chembl_id: row.get(1)?,
                parent_molecule_chembl_id: row.get(2)?,
                assay_chembl_id: row.get(3)?,
                assay_type: AssayType::from_code(&row.get::<_, String>(4)?),
                assay_variant_mutation: row.get(5)?,
                assay_variant_accession: row.get(21)?,
                target: TargetRef {
                    chembl_id: row.get(6)?,
                    pref_name: row.get(7)?,
                    organism: row.get(8)?,
                },
                standard_type: row.get(9)?,
                relation: Relation::parse(relation.as_deref()),
                value: row.get(11)?,
                units: row.get(12)?,
                upper_value: row.get(13)?,
                text_value: row.get(14)?,
                pchembl_value: row.get(15)?,
                data_validity_comment: row.get(16)?,
                potential_duplicate: row.get::<_, i64>(17)? != 0,
                activity_comment: row.get(18)?,
                document_chembl_id: row.get(19)?,
                document_year: row.get(20)?,
            })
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
                     (target_chembl_id, pref_name, organism, target_type, fetched_at)
                 VALUES (?1, ?2, ?3, ?4, ?5)
                 ON CONFLICT(target_chembl_id) DO UPDATE SET
                     pref_name = excluded.pref_name,
                     organism = excluded.organism,
                     target_type = excluded.target_type,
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
                 FROM target_detail WHERE target_chembl_id = ?1",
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
            Ok(TargetProtein {
                accession: row.get(0)?,
                description: row.get(1)?,
                relationship: row.get(2)?,
            })
        })?;
        let mut proteins = Vec::new();
        for protein in rows {
            proteins.push(protein?);
        }

        Ok(Some((
            TargetDetail {
                target: TargetRef {
                    chembl_id: target_chembl_id.to_string(),
                    pref_name,
                    organism,
                },
                target_type,
                proteins,
            },
            fetched_at,
        )))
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
pub fn default_cache_path() -> Result<PathBuf, CacheError> {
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
    Ok(base.join("chembl-terminal").join("chembl.sqlite3"))
}

/// Cache keys are case-insensitive, so `Imatinib` and `imatinib` share one.
fn alias_key(query: &str) -> String {
    query.trim().to_lowercase()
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
        ActivityRecord {
            activity_id: id,
            molecule_chembl_id: "CHEMBL941".to_string(),
            parent_molecule_chembl_id: Some("CHEMBL941".to_string()),
            assay_chembl_id: Some("CHEMBL846551".to_string()),
            assay_type: AssayType::Binding,
            assay_variant_mutation: Some("T315I".to_string()),
            assay_variant_accession: Some("P00519".to_string()),
            target: TargetRef {
                chembl_id: "CHEMBL1862".to_string(),
                pref_name: Some("Tyrosine-protein kinase ABL1".to_string()),
                organism: Some("Homo sapiens".to_string()),
            },
            standard_type: "IC50".to_string(),
            relation: Relation::parse(Some(relation)),
            value,
            units: Some("nM".to_string()),
            upper_value: None,
            text_value: None,
            pchembl_value: Some(7.4),
            data_validity_comment: None,
            potential_duplicate: true,
            activity_comment: None,
            document_chembl_id: Some("CHEMBL1144977".to_string()),
            document_year: Some(2003),
        }
    }

    fn sample_query() -> ActivityQuery {
        ActivityQuery {
            standard_types: vec!["Ki".into(), "Kd".into(), "IC50".into(), "EC50".into()],
            max_records: 5000,
        }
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

        let loaded = cache.get_activities("CHEMBL941").expect("load");
        assert_eq!(loaded, records, "cached rows must come back identical");

        let stamp = cache
            .activity_stamp("CHEMBL941", &sample_query())
            .expect("stamp")
            .expect("a stamp exists");
        assert_eq!(stamp.total_count, Some(2696));
        assert_eq!(stamp.stored_records, 3);
        assert!(stamp.complete);
        assert_eq!(stamp.chembl_release.as_deref(), Some("ChEMBL_37"));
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
                .activity_stamp("CHEMBL941", &other)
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

    #[test]
    fn a_fetch_of_other_types_replaces_the_earlier_one() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let other = ActivityQuery {
            standard_types: vec!["IC50".into(), "Potency".into()],
            max_records: 5_000,
        };
        for query in [&sample_query(), &other] {
            cache
                .put_activities(
                    "CHEMBL941",
                    query,
                    &[sample_record(1, "=", Some(40.0))],
                    Some(1),
                    true,
                    None,
                )
                .expect("store");
        }
        assert!(
            cache
                .covering_stamp("CHEMBL941", &sample_query())
                .expect("lookup")
                .is_none(),
            "its rows are gone, so its stamp must be too"
        );
        assert!(
            cache
                .covering_stamp("CHEMBL941", &other)
                .expect("lookup")
                .is_some()
        );
    }

    #[test]
    fn a_record_reached_through_two_compounds_is_kept_for_both() {
        let mut cache = Cache::open_in_memory().expect("cache");
        let salt_record = ActivityRecord {
            molecule_chembl_id: "CHEMBL1642".to_string(),
            ..sample_record(1, "=", Some(40.0))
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
                cache.get_activities(queried).expect("load"),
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

        let loaded = cache.get_activities("CHEMBL941").expect("load");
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
             PRAGMA user_version = 2;",
        )
        .expect("old layout");
        drop(old);

        let mut cache = Cache::open(&path).expect("reopened");
        assert_eq!(cache.stats().expect("stats").activities, 0);
        let records = [sample_record(1, "=", Some(40.0))];
        cache
            .put_activities("CHEMBL941", &sample_query(), &records, Some(1), true, None)
            .expect("store");
        assert_eq!(cache.get_activities("CHEMBL941").expect("load"), records);
    }

    #[test]
    fn compounds_and_aliases_round_trip() {
        let cache = Cache::open_in_memory().expect("cache");
        let compound = Compound {
            chembl_id: "CHEMBL941".to_string(),
            pref_name: Some("IMATINIB".to_string()),
            molecule_type: Some("Small molecule".to_string()),
            max_phase: Some(4.0),
            parent_chembl_id: Some("CHEMBL941".to_string()),
            properties: CompoundProperties {
                full_molformula: Some("C29H31N7O".to_string()),
                full_mwt: Some(493.62),
                alogp: Some(4.59),
                ..CompoundProperties::default()
            },
        };
        cache
            .put_compound(&compound, Some("ChEMBL_37"))
            .expect("store");
        cache.put_alias("Gleevec", "CHEMBL941").expect("alias");

        let cached = cache
            .get_compound("CHEMBL941")
            .expect("load")
            .expect("present");
        assert_eq!(cached.compound, compound);
        assert_eq!(cached.chembl_release.as_deref(), Some("ChEMBL_37"));
        assert_eq!(
            cache.resolve_alias("gleevec").expect("alias").as_deref(),
            Some("CHEMBL941"),
            "alias lookup must ignore case"
        );
        assert_eq!(cache.resolve_alias("aspirin").expect("alias"), None);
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
