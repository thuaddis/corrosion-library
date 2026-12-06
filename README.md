# Corrosion Library

A single-page reference for corrosion engineers:

- **Standards**: AMPP (NACE/SSPC) and DNV standards and recommended practices related to corrosion, searchable and filterable by threat.
- **Papers**: corrosion papers by DNV authors, filterable by topic (MIC, ML/AI, internal, external, failure analysis, cracking/H₂/CCS).
- **Models**: a summary of CO₂ corrosion and erosion models, with runnable calculators for de Waard–Milliams, NORSOK M-506, a FREECORP-type electrochemical model and four sand erosion models (Tulsa, DNV-RP-O501, Salama, API RP 14E).

The whole site is `index.html`; it needs no build step. Equations render with KaTeX loaded from cdnjs.

Model results are bare-steel screening estimates rebuilt from published equations. They are not the official NORSOK, FREECORP, Cassandra or SPPS software. Verify against the original sources before design use.
