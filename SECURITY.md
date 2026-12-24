# Security

Please do not put raw patient data, private cohort identifiers or
credentials in a public issue.

For a security problem in CellBoundary itself, write to
guynnglen9@gmail.com with the version, the command you ran and a
redacted report if one exists. Say what data could be exposed and how
you found it.

CellBoundary is early research software. There is no paid support and
no promised response time. A report that can be reproduced from
redacted files will get a useful answer faster than a screenshot.

## Checkpoint files

Checkpoint verification is metadata only. Missing comparable values stay UNKNOWN, and recorded values that contradict each other are INCOMPATIBLE. The verifier does not download model code, execute downloaded code, or load arbitrary checkpoint weights. A checkpoint file you supply is hashed as bytes. A config file you supply is parsed as JSON, and only allowlisted scalar fields are kept.
