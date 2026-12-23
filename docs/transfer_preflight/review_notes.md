# CB027 independent review

## Initial audit

Verdict FAIL for release as a conservative preflight engine. Real artifact claims passed. The engine could return overall PASS on malformed or internally inconsistent manifests. High severity findings covered weak typed validation, donor partition coverage and cross artifact overlap, hollow schemas, free text operation downgrade, self contradictory report validation and crashes on malformed input.

Fixes added strict typed validation, finite and consistency checks, donor partition coverage and cross artifact checks, nested schemas, enumerated operations, report disposition recomputation, exact gate contract, known difference precedence, batch logic correction, stability requirements, per gate evidence, run identity covering input hashes and engine version, Markdown details and missing fields, CLI overwrite guards and distinct exit codes.

## Reaudit

Verdict FAIL. Prior fixes held and real cases reproduced exactly. Remaining high severity false PASS cases were label order and probability width, donor remapping for the same cells, and manifest validation weaker than the published schema.

Fixes added label order failure, probability width consistency, same cell donor mapping failure, unknown field rejection, strict string and provenance types, batch crossed requirements, stability contradiction checks, stricter report validation, hard link overwrite protection, clean CLI input errors, complete per gate evidence in validation cases and adversarial tests for the named probes.

## Residual limits

Pretraining no overlap PASS requires a local evidence file whose hash matches. It still depends on the truth and completeness of that evidence. Batch PASS requires fully crossed recorded counts and does not prove absence of batch effects. Bounded pipeline comparison does not certify artifact geometry. A fabricated run identifier cannot be detected from a report alone without the input manifests. Evidence references are traceability records, not proof that a cited source supports every interpretation.

Final disposition after fixes is PASS WITH LIMITATIONS for the bounded Transfer Preflight slice. This is software and artifact compatibility validation only. It is not biological validation.
