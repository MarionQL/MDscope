# MDscope agent guide — clean scientific rebuild

## Authority and execution
Read the [approved scientific specification](docs/MEASUREMENTS.md), the relevant sections of [the clean rebuild blueprint](docs/SCIENTIFIC_REFACTOR_BLUEPRINT.md), and the active assignment in [#347](https://github.com/MarionQL/MDscope/issues/347). The specification pinned at 8d4016c2f7e32d716ad369e7fe8d7b2625ea49b2 controls scientific semantics. The blueprint and #347 control the replacement architecture and sequence. Older architecture, usage and validation documentation describes the reference implementation until replaced; it cannot impose legacy compatibility requirements.

- Use focused milestone PRs into `rebuild/scientific-contract`. One assignment (or an explicitly owner-approved batch under #347) and one independent review at a time; never direct main edits. Main, `refactor/scientific-contract` at 3d98d426f6a51fb5f762f79f36e4a3a71dc6f699, and PR #377 are historical references.
- Build the target directly. No backward compatibility, legacy caller migration, duplicate scientific owners, speculative registries, wrappers or compatibility layers. Reuse accepted #349/#359 contracts and extract only useful validated numerical functions and utilities. Do not delete research data.
- Eight scientific families organize numerical ownership, not scheduling. Explicit canonical request identity, shared source/fitted execution and replay, one evidence transaction, saved-only inference and reporting. Avoid dynamic discovery unless explicitly approved.
- Priorities: maintainability/extensibility 35%, scientific correctness/reproducibility 25%, usability 25%, computational efficiency 10%, documentation 5%. Blueprint adherence, science, integrity, recovery, bounded resources, scope and executed validation are mandatory gates.
- Remove legacy-only tests/workflows with obsolete code on the replacement branch. Extract independent numerical oracles and applicable integrity/recovery tests as functionality is implemented. Run the complete current supported suite and applicable CI on the exact candidate; never weaken scientific gates or claim unsupported capabilities work. Keep CI and packaging appropriate to the implemented subset.
- Inspect only relevant historical functions/tests; do not repeat broad baseline audits. Report exact revision, executed commands, results, resource counts, extension locality, justified abstractions and blueprint deviations. No automatic production replay, overwrite or release before #325.
- Add concise current documentation for each implemented interface. Prefer generated schema/reference from one authority. Keep unsupported features explicit. Use deterministic synthetic fixtures until authorized real-data validation.

## Coordinated implementation batches
Follow the owner-approved amendment in [#347](https://github.com/MarionQL/MDscope/issues/347#approved-coordinated-implementation-batches). Approved exceptions to one assignment per milestone:
- #355 + #368: derived scientific reducers and saved statistical inference, after #354 is accepted.
- #369 + #370: canonical publication architecture, after both derived assignments and all other prerequisites are accepted.

For each batch, use one agent, one coherent branch and one draft PR. Organize changes into independently understandable commits; reuse validated historical numerics, canonical infrastructure, fixtures and unchanged benchmark evidence when appropriate. Keep distinct estimands, uncertainty methods and figure families separate. Preserve individual issue scope, acceptance criteria, engineering grades, gate results and completion records. Run focused validation for each issue and complete integrated validation and CI on the exact combined candidate. Both issues must pass all gates before integration; close each only after successful integration. Stop for independent review before the next batch.

All scientific, architectural, integrity, recovery, resource and scope requirements remain unchanged. #354, #372, #373 and #325 remain separate milestones. No production replay or main promotion without existing explicit approval.

## Reference material
The prior integration revision retains all legacy source, tests, documentation, CI and accepted evidence. Use the pinned blueprint's estimator pathways to find numerical reference functions; extract scientific oracles, not legacy directory/schema expectations. Existing research outputs stay intact and can be reproduced using their historical revision.
