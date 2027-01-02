# Changelog

Notable changes to `chembl_api`. Versions follow
[Semantic Versioning](https://semver.org/).

## 0.1.1

- Added `Compound::canonical_smiles`.
- Fixed: `max_records` is now an exact limit. It was rounded up to a whole page,
  so asking for 5 records could return 1,000.
- Fixed: a `User-Agent` that is not printable ASCII is now refused with
  `ApiError::InvalidUserAgent`. It used to panic on the first request.

## 0.1.0

First release.

- `ChemblClient`, a blocking client for compounds, targets and bioactivity
  records: `status`, `molecule_by_id`, `molecules_by_name`, `target_by_id`,
  `target_detail`, `targets`, `assays` and `activities`.
- `targets` and `assays` look several IDs up at once (200 a request), halving a
  batch ChEMBL is too slow for, down to one ID per request. They return
  `TargetSummary` (with ChEMBL's `target_type`) and `AssayInfo` (confidence
  score, its description, and the BAO format).
- `canonical_standard_type` knows Ki, Kd, Km, IC50, IC90, EC50, EC90, AC50,
  GI50, CC50, TC50, LC50, MIC, MIC50, MIC90, MBC, Potency, Activity, Inhibition
  and ED50; `is_known_standard_type` says whether a spelling is one of them.
- `ClientConfig::new` takes your `User-Agent`. There is no default, because
  ChEMBL should be able to tell who is calling.
- `activities` covers every form of a parent compound, salts included, and
  reports rows it could not use.
- One request at a time, at least 350 ms apart. A 429 or 5xx is retried after
  `Retry-After`, or a backoff that doubles.
- A page that takes ChEMBL too long is asked for again at half the size.
- Bounds (`>`, `<`) and missing values are kept apart from exact ones.
- Returned types are `#[non_exhaustive]`, so a new ChEMBL field is not a
  breaking change. To build one, call its constructor (`ActivityRecord::new`,
  `Compound::new`, `TargetRef::new`, `TargetDetail::new`, `TargetProtein::new`,
  or `CompoundProperties::default`) and assign the other fields.
