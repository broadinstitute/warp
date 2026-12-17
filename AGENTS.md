# Agent Instructions

Start here for any agent work in this repository. This file holds the rules most tasks need; task guides live under [agents/](agents/), and the linked website docs are the source of truth for rules and rationale, so don't restate them here.

> **Never open, update or merge pull requests.** Work on a branch and push it when asked; the human manages the PR. Confirm a branch still exists before pushing to it: pushing to a deleted (post-merge) branch silently recreates it.

## Task guides

| Task | Guide |
| --- | --- |
| Debugging a failed Terra/WDL test (submission URL → failing task or metric, via the `fiss-mcp` tools) | [agents/fiss-mcp-runbook.md](agents/fiss-mcp-runbook.md) |
| Plumbing/Scientific tests, test inputs, `Verify*` compare tasks, `.github/workflows/test_*.yml`; failing CI checks such as CodeQL | [agents/ci-tests.md](agents/ci-tests.md) |
| WDL work beyond a small edit: testing a task fix, dead imports, GPU, preemptibility, retired Azure branches, file naming, optional-input defaults, Optimus chemistry | [agents/wdl-authoring.md](agents/wdl-authoring.md) |
| Pipeline docs pages and the Docusaurus site | [agents/pipeline-docs.md](agents/pipeline-docs.md) |

Other references: [BestPractices.md](website/docs/About_WARP/BestPractices.md), [PipelineRequirements.md](website/docs/About_WARP/PipelineRequirements.md), [TestingPipelines.md](website/docs/About_WARP/TestingPipelines.md) (branch model and test selection).

## Checklist before finishing any task

1. **Validate** every changed WDL and every WDL that imports it, transitively ([WDL Validation](#wdl-validation-mandatory)).
2. **Bump versions and changelogs** on every affected pipeline, cascade included ([Changelog and Versioning](#changelog-and-versioning)). Validation passing is not enough.
3. **One input contract per WDL:** you can't expose an input to one caller and hide it from another; removing an input from a shared task or sub-workflow means removing it from every caller.
4. **Workflow renamed, or inputs added, removed or renamed:** audit `example_inputs/` and `test_inputs/` JSONs and thread the change through `Test<Name>.wdl`; womtool doesn't check them ([ci-tests.md → Test inputs](agents/ci-tests.md#test-inputs)).
5. **Interface changed:** update `website/docs/Pipelines/<Name>_Pipeline/README.md` (link versions from the changelog; don't hardcode them) and run `yarn --cwd=website build` ([pipeline-docs.md](agents/pipeline-docs.md)).
6. **Documented defaults must match the code** ([wdl-authoring.md → Documented defaults](agents/wdl-authoring.md#documented-defaults)).
7. **After merging develop**, run the checks under [Git](#git).

## Repository Structure

- **`pipelines/wdl/`** — workflows by category; a pipeline's folder holds its WDL, `<Pipeline>.changelog.md`, `test_inputs/` and `example_inputs/` (`pipelines/nextflow/` is a placeholder).
- **`tasks/wdl/`** — shared tasks; **`structs/`** — struct definitions.
- **`verification/`** — `Verify<Pipeline>.wdl` compare workflows; **`verification/test-wdls/`** — the `Test<Pipeline>.wdl` CI wrappers.
- **`scripts/`** — build and validation (`common.sh`); **`wreleaser/`** — release-query CLI; **`website/`** — Docusaurus docs; **`all_of_us/`** — All of Us workflows.
- **`deprecated/`** — retired pipelines and tasks; nothing imports from it and no test runs it. Retire a WDL that nothing imports by moving it here (no version bump).
- **`.dockstore.yml`**, **`.github/workflows/`**, and **`pipeline_versions.txt`** (generated; never edit it).

`pipelines/broad/`, `pipelines/skylab/`, `tasks/broad/` and `tasks/skylab/` are retired; offer to clean up any remnants. Docker images live in [warp-tools](https://github.com/broadinstitute/warp-tools).

## WDL Validation (MANDATORY)

Run womtool on every changed WDL and on every WDL that imports it: a task can validate alone and still break a caller ([loop](agents/wdl-authoring.md#validating-a-task-and-its-importers)). womtool checks types and call signatures only.

```bash
java -jar ~/womtool-90.jar validate path/to/pipeline.wdl
```

If the jar is missing: `curl -sSLo ~/womtool-90.jar https://github.com/broadinstitute/cromwell/releases/download/90/womtool-90.jar`. `scripts/validate_wdls.sh` wraps it.

## Changelog and Versioning

Every pipeline has a `String pipeline_version = "major.minor.patch"` and a `<Pipeline>.changelog.md`. Classify each bump per [VersionAndReleasePipelines.md](website/docs/About_WARP/VersionAndReleasePipelines.md) and write entries per the [changelog style guide](website/docs/contribution/contribute_to_warp/changelog_style.md). Also:

1. **A change to a pipeline WDL or to a task it imports** needs a bump and a changelog entry on every affected pipeline. A change confined to `verification/**` needs neither; still validate it.
2. **One bump per branch:** if the branch's top changelog entry is already above `develop`'s version, add bullets to it.
3. **No backticks in changelog entries:** GitHub release notes don't render code spans.
4. **`pipeline_versions.txt`** is regenerated by `.github/workflows/update_versions_file.yml`, which commits to your PR branch after a push that changes a version or changelog date: `git pull` before your next push. Its commit's checks wait for approval, so push once more (an empty commit is fine) to test the PR head.
5. **Linked versions:** some pipelines cite a sub-workflow's version (ImputationBeagle cites ArrayImputationQuotaConsumed); update both.

### Cascading version bumps

Editing a `tasks/wdl/` task bumps every pipeline that imports it, directly or transitively; "No functional impact" is a fine entry. Get the list from the tool, not by hand: **commit first** (the script diffs committed `HEAD`, so it can't see uncommitted edits and will report all-valid), then run `scripts/validate_release.sh -g origin/staging` until it reports all valid (`-i true` checks changelogs only); CI runs the same checks. Then run `scripts/find_unused_wdl_imports.sh` and drop dead imports from pipelines the cascade bumps anyway ([Unused imports](agents/wdl-authoring.md#unused-imports)).

## WDL Style

- **Imports** are relative (`import "../../../tasks/wdl/Utilities.wdl" as utils`); a bad path is the most common validation failure.
- **Format and names:** `version 1.0`, 2-space indentation. Tasks and call aliases are `UpperCamelCase`, variables `lowercase_underscore`. No lifecycle words (`Updated`, `New`, `V2`, …) in file or workflow names ([file naming](agents/wdl-authoring.md#file-naming)).
- **Order:** workflow inputs required, then [optional](website/docs/About_WARP/VersionAndReleasePipelines.md#patch-micro-changes) (a default or a `?`), then runtime settings. Task sections input → command → output → runtime, with one input argument per line in the command.
- **`meta { allowNestedInputs: true }`** for Terra.
- **`command` blocks:** `<<<` / `>>>` for bash, `<<CODE` / `CODE` for inline Python; never quote the delimiter (`<<'EOF'` disables interpolation). Inside `<<<`, only `~{}` is WDL: `${name}` is bash, so a task input written that way expands empty. Keep `~{}` out of Python f-strings (`'~{prefix}_output.txt'`).
- **Input validation errors** use `ErrorWithMessage` (`tasks/wdl/Utilities.wdl`).
- **Per-sample outputs:** take a `String input_id` and prefix every output file name with `~{input_id}_`.
- **Scripts and images:** complex or reusable processing goes into [warp-tools](https://github.com/broadinstitute/warp-tools) images; inline WDL is for simple file, string, validation and branching logic. Never hand-write an image pin: use `python3 scripts/image_pins.py pin` ([update_warp_tools_image.md](website/docs/contribution/contribute_to_warp/update_warp_tools_image.md)); older pins convert when their image next changes.

## Git

- **Branch with `git checkout --no-track -b <branch> origin/develop`.** With tracking, `git push` refuses and `git pull` compares against develop; otherwise push once with `git push -u origin <branch>`.
- **Merge conflicts:** resolve `.wdl` files, then `.dockstore.yml`, then changelogs. Take develop's higher version plus 0.0.1, fix import paths, re-date the changelog entry, and validate every changed WDL.
- **After merging develop:** remove duplicate `pipeline_version` lines (keep the higher), and check that no `tasks/broad/` or `tasks/skylab/` imports came back and that `.dockstore.yml` paths still exist.

  ```bash
  grep -rc --include='*.wdl' 'String pipeline_version *=' pipelines/wdl | grep -v ':[01]$'
  ```
- **Release tags** are `<Pipeline>_v<version>` on master (`git for-each-ref 'refs/tags/Optimus_v*' --sort=-creatordate`); `git describe` from develop finds none. `<Pipeline>_develop` tags move on every merge to develop, so fetch with `git fetch --tags --force`.

## Jupyter Notebooks

Never hand-write `.ipynb` JSON: build notebooks with `nbformat`, then run `jupyter nbconvert --to notebook --execute --inplace …` (install `nbconvert` and `ipykernel` in the environment if missing). Deliver an executed notebook or stop and ask.

## Recording New Agent Guidance

Record a recurring agent mistake in the matching guide under [agents/](agents/), or here only if most tasks need it. Check first that it isn't already covered, keep it short, and link to the canonical doc. When asked to update these files from a session, follow [agents/reflections.md](agents/reflections.md).
