## Change and scientific contract

- What changes, and why?
- Which inputs, units, coordinate frames, replicate populations or saved-output paths are affected?
- Which existing outputs/checkpoints must remain compatible?

## Documentation and architecture

- [ ] Reviewed affected architecture/implementation, configuration, output contracts and scientific documentation; updated changed behavior in this PR or explained why none changed.
- [ ] Regenerated affected generated documentation and verified its consistency; migration/recalculation requirements and unresolved limitations are explicit when relevant.

## Validation

- [ ] Targeted tests and affected CLI path exercised (list commands/results).
- [ ] Required Python 3.11–3.13 and minimum-dependency checks reviewed (pending checks reported explicitly).
- [ ] Real-trajectory checks reviewed when relevant; limitations stated.

## Plotting changes (if applicable)

- [ ] Opened the **condition-first figure preview** at artifact root `index.html` and the **code-revision comparison** at `review/index.html`.
- [ ] Reviewed base/head plots for axes, labels, units, legends, missing data, clipping and color mappings.
- [ ] Included a link to the visual artifact and described the intended differences (or explained why there should be none).
- [ ] Added a deterministic saved-data example if a changed renderer was not covered by the gallery.

Synthetic previews verify rendering only; they do not demonstrate statistical validity or physical convergence.
