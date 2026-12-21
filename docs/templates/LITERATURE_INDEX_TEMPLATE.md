# Local Literature & Preprint Harvest Index (`LITERATURE_INDEX.md`) — Damask

> Copy to `docs/LITERATURE_INDEX.md` when starting literature harvesting. Store raw papers and plain-text/Markdown conversions in gitignored `scratch/literature/` (**never** commit raw PDFs).

---

## Local Storage & Text-Conversion Convention (Gitignored)

- `scratch/literature/raw/` — downloaded open-access PDFs, arXiv `.tex` tarballs, or PMC/bioRxiv XML/HTML.
- `scratch/literature/text/` — plain-text / Markdown conversions (`<slug>.md` or `<slug>.txt`) for fast agent inspection.
- Conversion priority: (1) arXiv `.tex` source, (2) PMC/bioRxiv full-text XML/HTML, (3) `pdftotext -layout` / `pymupdf`, (4) paywalled papers logged as `PAYWALLED (metadata/abstract only)`.

## Universal Audit-Harvest Rule

Whenever any agent retrieves or opens a paper during development, external audit, `M0`, `M5`, or `M6`, check this index first. If absent, save raw source + converted `.md`/`.txt` into `scratch/literature/` and append a row below.

---

## Harvested Papers & Preprints

| Slug | Year & First Author | Title & Venue / arXiv / DOI | Local Text Path (`scratch/literature/text/...`) | Raw Path (`scratch/literature/raw/...`) | Added By / Stage | Key Metrics, Baselines & Relevance |
|---|---|---|---|---|---|---|
| `burge1992_oligos` | 1992 Burge, Campbell, Karlin | Over- and under-representation of short oligonucleotides (PNAS, PMC48449) | `<pending>` | `<pending>` | `Proposal §11` | Origin of Kirkwood relative abundance statistic |
