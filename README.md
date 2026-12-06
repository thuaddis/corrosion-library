# Corrosion Library

A single-page reference for corrosion engineers:

- **Standards**: AMPP (NACE/SSPC) and DNV standards and recommended practices related to corrosion, searchable and filterable by threat.
- **Papers**: corrosion papers by DNV authors, filterable by topic (MIC, ML/AI, internal, external, failure analysis, cracking/H₂/CCS).
- **Corrosion database**: external corrosion of buried steel from 24 published sources. Shows the effect of each soil parameter on corrosion rate and corrosivity, a soil corrosivity checker (EN 12501-2, AWWA C105, NACE, ASTM G187, DNV, AASHTO, FDOT and more), a searchable data explorer, the site datasets and the source list.
- **Models**: a summary of CO₂ corrosion and erosion models, with runnable calculators for de Waard–Milliams, NORSOK M-506, a FREECORP-type electrochemical model and four sand erosion models (Tulsa, DNV-RP-O501, Salama, API RP 14E).

The page is `index.html`; the database section adds `database.js` and `data/corrosion-db.js`. No build step is needed to serve it.

To update the database from a new version of the workbook (needs Python with openpyxl):

```bash
python3 tools/build_db.py "/path/to/External Corrosion Literature Data v4.xlsx"
```

This rewrites `data/corrosion-db.js`. Keep the workbook's tab names and column headers the same, or update `database.js` to match. Equations render with KaTeX loaded from cdnjs.

Model results are bare-steel screening estimates rebuilt from published equations. They are not the official NORSOK, FREECORP, Cassandra or SPPS software. Verify against the original sources before design use.
