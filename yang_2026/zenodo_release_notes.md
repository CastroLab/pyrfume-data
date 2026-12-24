# OdorNet v1.0.0 Release Notes

This is the OdorNet v1.0.0 data archive prepared for public dataset release and Zenodo deposition.

## Archive Identifiers

- DOI: `10.5281/zenodo.19838456`
- Zenodo record: `https://zenodo.org/records/19838456`
- Zenodo community: `https://zenodo.org/communities/nku-logic/`
- GitHub repository: `https://github.com/NKU-DOIE/OdorNet`

## Included Files

- Full, train, and validation aligned molecule-label CSV files.
- Row-wise source provenance files in JSON Lines and CSV formats.
- SEA taxonomy metadata, including AI-assisted strong/weak mappings and expert-corrected mappings.
- Raw source-level molecule table used to reproduce source provenance.
- Data dictionary, data-only README, and SHA-256 checksum manifest.

## Split Policy

The validation/evaluation split is sampled from molecules with complete labels, so validation metrics do not contain unresolved labels. Molecules with any unresolved label are retained in the training split, allowing downstream users to apply Drop, Union, or Intersection missing-label policies.

## Notes

This archive is data-only. Reproducible notebooks, reusable loading utilities, and baseline scripts are maintained in the GitHub repository.
