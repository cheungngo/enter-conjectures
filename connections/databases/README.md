# Reproducible Analytical Databases (`databases/build/`)

Binary databases (`enter_kg.sqlite` with SQLite FTS5 full-text index) and graph exports (`enter_kg.graphml`) stored in `databases/build/` are **reproducible build products** generated deterministically from the canonical JSONL files in `knowledge/`.

Canonical source of truth always resides in version-controlled `knowledge/*.jsonl`.
