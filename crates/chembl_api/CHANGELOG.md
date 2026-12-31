# Changelog

Notable changes to `chembl_api`. Versions follow
[Semantic Versioning](https://semver.org/).

## 0.1.0

First release.

- `ChemblClient`, a blocking client for compounds, targets and bioactivity
  records: `status`, `molecule_by_id`, `molecules_by_name`, `target_by_id`,
  `target_detail` and `activities`.
- `ClientConfig::new` takes your `User-Agent`. There is no default, because
  ChEMBL should be able to tell who is calling.
- `activities` covers every form of a parent compound, salts included, and
  reports rows it could not use.
- One request at a time, at least 350 ms apart. A 429 or 5xx is retried after
  `Retry-After`, or a backoff that doubles.
- A page that takes ChEMBL too long is asked for again at half the size.
- Bounds (`>`, `<`) and missing values are kept apart from exact ones.
