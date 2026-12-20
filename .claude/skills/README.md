# Agent skills

Project skills for Claude Code agents working in this repo (auto-discovered from `.claude/skills/`).

| Skill | What it does | Source (MIT) |
|-------|--------------|--------------|
| `ponytail` | Lazy-senior-dev mode: smallest complete change, short replies. `/ponytail lite\|full\|ultra` | [dietrichgebert/ponytail](https://github.com/dietrichgebert/ponytail) @ 5cc6136, `skills/ponytail` |
| `ponytail-review` | Review a diff/commit/PR: bugs, safety, load, missing tests, what to cut. Changes nothing | same repo, `skills/ponytail-review` |
| `ponytail-audit` | Same review over the whole repo (or a named folder), ranked. Changes nothing | same repo, `skills/ponytail-audit` |
| `ponytail-debt` | Lists every `shortcut:` comment as a debt ledger | same repo, `skills/ponytail-debt` |
| `ponytail-task-to-pr` | User-invoked only: task -> branch -> PR -> review/fix rounds on GitHub (needs `gh`) | same repo, `skills/ponytail-task-to-pr` |
| `grill-me` | User-invoked only (`/grill-me`): relentless interview to sharpen a plan; delegates to `grilling` | [mattpocock/skills](https://github.com/mattpocock/skills) @ 7dd7987, `skills/productivity/grill-me` |
| `grilling` | The interview itself; also triggers on "grill" phrases | same repo, `skills/productivity/grilling` |
| `lab-notebook` | User-invoked only (`/lab-notebook <what you want>`): rules for building a sim / bench / sim-vs-lab notebook from existing `onn` calls only | written for this repo |

Copied verbatim (except `lab-notebook`). Skipped from ponytail: `ponytail-help` and `ponytail-gain` (describe the plugin install/benchmarks, not useful here). To update, re-copy the `SKILL.md` from the source repo.
