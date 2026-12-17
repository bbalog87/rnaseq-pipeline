# Security

rnaseq-pipeline is an analysis tool for research use. It runs locally, opens no network ports and needs internet access only to fetch MSigDB collections on first use (`--msigdb`).

## Supported versions

Fixes are made on the latest release only.

| Version | Supported |
|---|---|
| 1.0.x | Yes |

## Reporting a vulnerability

Please do not open a public issue for a security problem, for example a way in which crafted input files or configuration files could run commands. Report it privately through GitHub ([Security tab, "Report a vulnerability"](https://github.com/bbalog87/rnaseq-pipeline/security/advisories/new)) or by email to balogog87@gmail.com. You will receive an answer within 14 days.

## Data protection

The pipeline sends no data anywhere. Do not attach count tables, sample sheets or reports that contain patient or otherwise confidential data to issues or pull requests.
