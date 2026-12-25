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

## Geneformer experiment dictionaries

The boundary above covers the preflight and inspect product paths.
The separate Geneformer experiment path is different. It reads three
upstream dictionary files in pickle format, and unpickling a file
executes code from that file. Those three files are therefore only
unpickled after their exact bytes match SHA-256 digests pinned in
`src/cellboundary/geneformer.py`. A file that does not match its pin
is refused and nothing in it runs. Point the experiment path only at
a model directory you trust, and treat a pin mismatch as a sign the
files are not the expected upstream dictionaries. Do not update a pin
to match a file from an untrusted source.

## Report verification

Reports are not signed. `verify-report` recomputes evidence digests
from local files and checks that every evidence reference claimed by
the gates is present in the evidence items. It does not authenticate
the report itself. Someone who edits a report can also edit its gate
results and claims, so a verified result means the listed evidence
bytes match the listed digests. It does not prove the report is the
one originally issued. Keep the original report digest somewhere the
editor does not control if that distinction matters.

Redacted reports retain run identifiers, counts, shapes, timestamps
and digests so they still validate. That makes a redacted report a
confirmation oracle for a reader who already holds a candidate
manifest or evidence file and wants to check whether it matches.
Redaction is pseudonymization, not anonymization.
