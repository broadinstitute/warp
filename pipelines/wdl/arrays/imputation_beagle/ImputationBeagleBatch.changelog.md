# 2.0.0
2026-12-02 (Date of Last Commit)

### Breaking changes
* Remove inputs `beagle_phase_memory_in_gb` and `beagle_impute_memory_in_gb`

### Additional changes
* Use predefined machine types with WDL-implemented retry for Phase and Impute tasks. Requires new workflow inputs to define the desired machine types.

# 1.0.1
2026-10-26 (Date of Last Commit)

* Updated a task in the imported ImputationBeagleTasks that is not used in this workflow

# 1.0.0
2026-10-21 (Date of Last Commit)

* Initial version of batching wdl to be used with ImputationBeagle.
