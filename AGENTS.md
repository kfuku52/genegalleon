<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=15; sha256=5b1ab97e403fd5da6de89933816e78c124a0d6d6cfc52d395f8639cf4d33824d -->
# Common agent policy

Repository-specific instructions refine or override these defaults.

## Goal and deliverables

Identify the requested outcome, deliverables and observable acceptance criteria.
Use relevant examples and contracts to choose a check that could fail. For a review,
investigation or plan, deliver that analysis. For implementation, keep working
through verification within the authorized scope. Resolve routine choices
without asking for approval of intermediate steps.

## Execution and verification

- Choose the simplest approach that meets the criteria. For long work, check
  progress against them and resume unfinished items after interruptions.
- Exercise affected behavior in the actual target. Use the repository's checks
  for the change and phase. On failure, diagnose the cause, correct it within
  scope and rerun affected checks. Change approach if progress stalls. Never
  weaken checks or hide errors to get a pass.
- If a decision, permission or dependency blocks one part, finish independent
  work. Verify the outcome of an uncertain external write before retrying.
  Stop at verified completion, an explicit limit or a concrete blocker
  with no authorized way forward.
- Finish by checking each deliverable and reviewing the diff. Report results,
  evidence and any unmet criteria, including skipped checks and blockers.

## Document editing

In Word and similar editors, use the application's default user name for new
tracked changes and comments, with configured initials as-is where supported,
unless explicitly directed otherwise. Never guess missing values or use the
assistant's name as a fallback. Preserve attribution for the original creator
and existing reviewers. Verify attribution in the saved document.

## Repository constraints

- Inspect the worktree and preserve unrelated edits. Keep the task branch or
  use the default branch for new work unless directed otherwise.
- Preserve public APIs, formats and saved data unless a breaking change is
  authorized. Update affected consumers, tests and docs together.
- Validate at trust boundaries and after relevant mutation. Reuse internal
  guarantees. Add runtime checks for concrete failure modes or requirements.
  Keep one-off audits out of normal runs.
- Require demonstrated incompatibility for library pins or upper bounds.
  Keep reproducibility locks separate.

Use the matching skill in `.agents/skills/` for the work in scope.

| Work | Skill | Acceptance |
| --- | --- | --- |
| GitHub push or release | `prepare-github-push` | Version bumped for push, protections and scope preserved |
| Software performance | `benchmark-performance` | Comparable measurements and equivalent results |
| GitHub Actions | `optimize-github-actions` | Required coverage retained, no untrusted PR code on self-hosted runners |
<!-- END KF AGENT POLICY -->

# GeneGalleon verification

Select checks from [Development and Tests](docs/development-and-tests.md#choose-checks-for-a-change).
Use `README.md` for setup and workflow context. For stage changes, follow the matching
`workflow/gg_*_entrypoint.sh` into `workflow/core/gg_*_core.sh`; shared helpers
live in `workflow/support/`. Use [Repository Layout](docs/repository-layout.md)
only when the owner is unclear.

Run commands from the repository root:

- `bash ./dev lint`: shell syntax, Ruff, and configuration checks on the host;
  see the development guide for prerequisites and the macOS Bash limitation.
- `bash ./dev config-check`: check entrypoint forwarding metadata with Python 3.
- `bash ./dev check smoke`: existing small container smoke lane.
- `bash ./dev check fast workflow/tests/test_validation_runner.py -x`: example
  focused check; choose the actual file and lane from the development guide.
- `bash ./dev build`: provision a local Docker development image when needed;
  this downloads and compiles dependencies, so it is not a quick check.

Use [validate-change](.agents/skills/validate-change/SKILL.md) for repeated
selection and reporting. The development guide owns the test map. No separate
type checker is configured.

## Demo-based validation

Use the [reproducible plant demo](docs/demo.md) for workflow integration
and regression testing.

- Run `bash ./dev demo` for routine integration checks.
- Run `bash ./dev demo wide` after substantial workflow changes.
- Inspect `report.json` and `coverage.tsv` for actual stage execution,
  output checks and untested flags.
- When adding features, extend the demo generator,
  [coverage registry](workflow/demo/coverage.tsv) and output checks where applicable.
- Preserve deterministic regeneration and keep the dataset small,
  portable and offline-capable.
- Use fresh temporary workspaces. Never overwrite curated data.

## Preserve Research Inputs and Contracts

Entrypoint editable blocks, `workflow/gg_common_params.sh`, scheduler directives,
and path overrides can contain project-specific settings. Preserve them unless
the task calls for changing them. Read [configuration](docs/configuration-and-common-parameters.md)
and [input conventions](docs/input-conventions.md) before changing forwarding,
species identifiers, CDS/protein mode, genetic codes, trait missingness, or
calibrations. Do not adjust scientific thresholds or models to make tests pass.
Preserve CLI/API behavior and output schemas, identifiers, and archive layouts;
check affected readers as well as writers.

Treat `workspace/input/` as curated data, and `workspace/output/`,
`workspace/downloads/`, `workspace/db*/`, SIFs, build caches, and benchmark/review
artifacts as data rather than incidental cleanup targets. Fixture regeneration
requires [dataset provenance](docs/test-dataset.md). Use test temporary directories
for reproductions; a normal workflow or debug harness can write persistent outputs.

Verify the intended diff with `git diff --check`. Report the runtime, commands
and coverage gaps. Distinguish host, Docker and SIF evidence.

# Agent / Developer Validation Policy

## Upstream program version policy

Do not commit default versions, tags, or commit SHAs for upstream programs.
Container source defaults must follow the moving branches declared in
`container/source_branches.env`. Build wrappers may resolve those branches to
commits in memory so all platforms in one build use the same snapshot, and
callers may provide a `*_REPO_SHA` for a one-off reproduction or debugging
build, but resolved SHAs must never be copied back into repository defaults.

Cryptographic hashes used only to verify downloaded artifacts, digest-pinned
base images and GitHub Actions, and compatibility constraints with a documented
demonstrated incompatibility are outside this rule.

Use a GeneGalleon container runtime for workflow integration, R helpers,
and toolchain-dependent validation. For those changes, read
[runtime validation](docs/agent-runtime-validation.md). Host syntax and narrow
static checks are sufficient only when runtime dependencies do not matter;
do not claim SIF compatibility from host or Docker results.

Do not absorb dependency-side defects into GeneGalleon or add workarounds for
older dependency behavior; identify and fix/update the owning dependency.

# Core Workflow Architecture

Keep `workflow/core/gg_*_core.sh` as self-contained workflow implementation scripts. Do not split their functions or ordered execution stages into `workflow/core/stages/`, per-stage shell fragments, or sourced function libraries merely to reduce file size or reorganize code.

Changes to this architecture require explicit user approval. Without that approval, edit the matching core script in place and preserve its existing execution order.
