# Extend MDscope

```mermaid
flowchart LR
    E[Estimator contract] --> O[Options and binding]
    O --> K[Frame evidence producer]
    K --> A[Saved inference adapter]
    A --> C[Composition compatibility]
    C --> R[Shared reporting and receipts]
```

| Change | Edit | Verify |
|---|---|---|
| An approved estimator | [Measurement and evidence roles](../../src/mdscope/contracts/measurements.py), [YAML options](../../src/mdscope/config/options.py), the owning analysis and execution route | Independent numerical oracle, exact binding and recovery, reviewed meaning and limitations |
| Saved inference | [Dispatch](../../src/mdscope/statistics/dispatch.py) and the owning statistics module | Estimand, temporal dependence, replica support, contrast direction and bounded reads |
| Figure composition | [Reporting contracts](../../src/mdscope/contracts/reporting.py) and the owning renderer in [reporting](../../src/mdscope/reporting) | Actual saved fixture, exact exports, page admission and legible support indicators |

Update the manual and regenerate the references. Reuse the existing scientific identity, evidence transaction, inference policy and shared layout interfaces.
