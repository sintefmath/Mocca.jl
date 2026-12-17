---
name: release
description: Release a new version of Mocca.jl. Opens a release pull request from a new branch release-X.Y.Z (the Project.toml version bump) with drafted release notes in its description, for the maintainers to review and edit; merging it registers the version in Julia's General registry, and TagBot then tags it and publishes the GitHub release. Use when the user asks to release, publish or register Mocca, e.g. "Release version 0.2.1", "release Mocca". With no version given, the patch number (z in x.y.z) goes up by one.
argument-hint: "[X.Y.Z]"
---

# Releasing Mocca.jl

`main` is protected, so every release goes through a release pull request:

1. **This skill opens the PR.** The branch is `release-X.Y.Z`, made from `origin/main`, and holds a single commit:
   - `Bump version to X.Y.Z`, changing only `Project.toml`; or
   - an empty commit `Release X.Y.Z`, if `Project.toml` on `main` already says X.Y.Z. GitHub won't open a PR for a branch without commits.

   The PR is titled `Release Mocca X.Y.Z`, and its description holds the release notes between the markers `<!-- BEGIN RELEASE NOTES -->` and `<!-- END RELEASE NOTES -->`. CI runs on the PR as usual.
2. **The maintainers review the PR,** and edit the notes in its description if they want to. The `check` job of the Release workflow (`.github/workflows/Release.yml`) re-checks the version and the notes after every push or edit.
3. **A maintainer merges it.** Linear history is required, so that means "Squash and merge" or "Rebase and merge". The Release workflow's `register` job then comments `@JuliaRegistrator register` with the notes from the final description on the merge commit, as `github-actions[bot]`.
4. **General registers it.** Registrator opens a pull request in JuliaRegistries/General, and General's AutoMerge merges it about 20 minutes later if its checks pass.
5. **TagBot publishes it.** TagBot (`.github/workflows/TagBot.yml`) tags `vX.Y.Z` and publishes a GitHub release whose text is the notes.

This skill does step 1, and follows steps 3–5 if the user asks. The helper script does the mechanical parts. It reads `origin/main` and builds the release commit on the side, so it never touches the user's checkout or uncommitted changes:

```bash
S=.agents/skills/release/scripts/release.py   # run from the repo root
```

These instructions are written for a coding agent, but a maintainer can follow them by hand: run the same commands and write the notes yourself. `$S --help` lists the script's subcommands. It needs Python 3, `git` and an authenticated `gh`.

## Rules

- **Only ever push the `release-X.Y.Z` branch.** Never push to `main`, never create or push tags, and never comment `@JuliaRegistrator` yourself: the Release workflow and TagBot do those after the merge.
- **The release commit holds only the version bump,** or nothing at all. Anything else, such as compat changes or docs fixes, goes through a normal PR first.
- **A registered version is final.** Once the General PR merges, the version cannot be changed or reused, and fixes go into the next patch release.
- **Dry runs:** if the user asks for a dry run, use `open-pr --dry-run`, which pushes and opens nothing.

## 1. Check

```bash
$S status [X.Y.Z]
```

It prints `key: value` lines, then `WARNING:` and `ERROR:` lines.

- **`ERROR`**: stop. Explain the problem and how to fix it. For example, General only auto-merges the next version in sequence, so after 0.2.0 it accepts 0.2.1, 0.3.0 or 1.0.0 and nothing else.
- **`ci_on_base` is not `success`**: stop. CI must have passed on the `main` commit the release is made from.
- **`WARNING`**: pass each one on to the user. Missing Release workflow or TagBot template on `main` mean the setup is not merged yet; ask before going on.
- **Version:** tell the user which version this is and why (`target`, `reason`). If no version was given, the result is a patch bump, but the changes look breaking, say so and suggest a minor bump instead. Breaking changes include removed or renamed exported names and changed defaults that change results. In 0.x, a minor bump is the breaking one.

Keep `target`, `breaking`, `previous_tag` and `base` for the steps below.

## 2. Gather what changed since `previous_tag`

- **Commits:**
  ```bash
  git log --format='%h %an: %s%n%n%b' PREV..origin/main
  ```
- **Merged pull requests and their descriptions:**
  ```bash
  gh pr list -R sintefmath/Mocca.jl --state merged --base main --search "merged:>=$(git log -1 --format=%cs PREV)" --json number,title,author,body,url
  ```
- **Public API:** look at the changes to `export` lines (`git diff PREV..origin/main -- src/`) and to the manual (`git diff --stat PREV..origin/main -- docs/src`).
- **Unclear commits:** read the diff wherever a commit message doesn't say what changed for users.
- **GitHub's generated block** (the "What's Changed" PR list, new contributors and the "Full Changelog" link):
  ```bash
  $S generated-notes X.Y.Z
  ```

## 3. Draft the notes

Write them to a new temporary file (`mktemp --suffix=.md`), in the format below.

### Format

The notes have two parts:

1. **Sections written for users**, which you draft.
2. **GitHub's generated list** of merged pull requests and the compare link, which you tidy.

The sections always come in this order, with these headings exactly. Leave out any section with nothing to say.

```markdown
<Intro: one to three sentences, no heading.>

## Updating

- <Step users must take.>

## New

- **Lead-in phrase.** One to three sentences on what it does and how to use it. See [Page title](https://sintefmath.github.io/Mocca.jl/stable/page).

## Changes that may affect you

- **Lead-in phrase.** What changed, what it was before, and what users should do.

## Fixes

- **Lead-in phrase.** What went wrong, as a user would have seen it.

## What's Changed
* <PR title> by @user in https://github.com/sintefmath/Mocca.jl/pull/N

## New Contributors
* @user made their first contribution in https://github.com/sintefmath/Mocca.jl/pull/N

**Full Changelog**: https://github.com/sintefmath/Mocca.jl/compare/vA...vB
```

- **No title.** Start with the intro paragraph, without a `#` heading or the version number: the PR title and the GitHub release carry the version. The intro says what the release brings, in one to three sentences. For a breaking release, it says the release is breaking.
- **Updating:** include it only when users must act, for example after removed or renamed functions, changed defaults or new input formats. Write imperative steps: raise the compat entry, replace a removed function with its successor, convert inputs. Link the migration page if there is one.
- **New:** one bullet per feature, most useful first.
  - Each bullet starts with a bold lead-in phrase that ends with a full stop inside the bold, e.g. `**Gas properties.**`.
  - Then come one to three plain sentences on what the feature does for a user and how to call it, with function, type and keyword names in backticks.
  - End with `See [Page title](url).` when a manual page covers it.
  - Small items can go last as plain bullets without a lead-in.
- **Changes that may affect you:** changed behaviour, renamed or removed API, changed defaults or units, results that move, and new dependency bounds.
  - Use a bold lead-in when the bullet is longer than a sentence.
  - Say what it was before when users will compare.
  - Say what to do when users need to act.
- **Fixes:** what went wrong as a user saw it, then that it now works.
  - If fixes change results compared with the previous release, say so in a line above the list.
  - Give numbers only when the source gives them, e.g. "breakthrough comes 2.2% later".
- **What's Changed:** GitHub's generated list, one line per merged pull request.
  - Keep the bare URLs and `by @user in`; GitHub turns them into links.
  - Rewrite titles that are branch names, such as "Claude/gas thermodynamics transport", into a short sentence about the change; the PR description usually has one.
  - Keep "New Contributors" only for people, not for bots such as `@dependabot[bot]`.
  - The last line is always the "Full Changelog" compare link.
- **Style:**
  - Write for the people who use Mocca to model processes, not for its maintainers: what changed for them, not how the code changed.
  - Leave refactors, CI, tests and dependency bumps out of the sections you write; they still show up under What's Changed.
  - Plain, factual language in the present tense, with no marketing words and no emoji.
  - Bullets are `-` in the sections you write and `*` in GitHub's list, as it generates them.
- **Length:** a bullet is one to three sentences.
  - A patch release is often just an intro line, Fixes and What's Changed.
  - A minor release should fit on one screen, about 40–60 lines. If it runs longer, merge related bullets and leave detail to the manual.
- **No invented claims:** every number, speed-up or claim must come from a commit message, a PR description or the code.
- **Doc links:** link `https://sintefmath.github.io/Mocca.jl/stable/<page>`, but check that each page exists under `/dev/`: `curl -s -o /dev/null -w '%{http_code}' -L https://sintefmath.github.io/Mocca.jl/dev/<page>` must print 200. `/stable/` still shows the previous release until TagBot's tag starts the docs build, which moves it to this release a few minutes after the release is published, so pages new in this release 404 there until then.
- **Forbidden text:** never write five backticks in a row (Registrator uses them to fence the notes), and never write the release-notes markers.

## 4. Open the release PR

```bash
$S open-pr X.Y.Z NOTES_FILE            # add --dry-run to push and open nothing
```

It runs the checks from step 1 again, checks the notes, creates `release-X.Y.Z` with the release commit, pushes it, and opens the PR. It prints `pr: <url>`. On `ERROR`, fix the problem and run it again.

Then tell the user:

- **The PR link,** and the version and why, including whether it is breaking.
- **What the branch holds:** the version bump, or an empty commit.
- **Mentions:** the `@user` mentions in the notes notify those people.
- **Next steps:** the maintainers can edit the notes in the PR description. Merging the PR registers the version, and TagBot then publishes the release. The notes are read from the description when the PR is merged.

Then stop, unless the user asks you to follow the release.

## 5. Follow the release (only if the user asks)

Each wait can take minutes to days. Run it in the background if you can, and act when it exits instead of polling.

1. **Wait for the merge:** `$S wait-release-pr N` waits up to 7 days. It prints `merge_commit: SHA`, or exits 1 if the PR was closed.
2. **Wait for Registrator:** `$S wait-registrator SHA` prints `registry_pr: M`. If it times out, look at the Release workflow's `register` job (`gh run list -R sintefmath/Mocca.jl --workflow Release.yml`).
3. **Wait for General:** `$S wait-registry-pr M`.
   - Exit 0: merged.
   - Exit 1: the General PR was closed. Tell the user and stop.
   - Exit 3: AutoMerge is blocked, and the script prints the AutoMerge comment. If the problem is the notes, fix them in the (merged) release PR's description and register again, as described under "Fixing a release" below. For anything else, such as compat bounds, explain it and ask the user.
4. **Wait for the GitHub release:** `$S wait-github-release X.Y.Z`. If it times out, run `gh workflow run TagBot.yml -R sintefmath/Mocca.jl` and wait again.
5. **Finish:** report the release URL and the General PR URL. Note that `] up Mocca` can take a little while to see the new version.

## Fixing a release

- **Before the merge:** push fixes to `release-X.Y.Z`, or edit the description. To abandon the release, close the PR and delete the branch:
  ```bash
  git push origin --delete release-X.Y.Z && git branch -D release-X.Y.Z
  ```
- **The `register` job failed, or the notes need changing before General merges:** fix the cause, for example by editing the merged PR's description, then register again:
  ```bash
  gh workflow run Release.yml -R sintefmath/Mocca.jl -f pr=N
  ```
  This updates the General PR.
- **To stop General merging:** comment on the General PR, for example "Please hold: fixing the release notes.". This blocks AutoMerge, and closing the General PR abandons the registration. The merged version bump stays on `main`.
- **After General has merged:** the version is final. The text of the GitHub release can still be changed with `gh release edit vX.Y.Z -R sintefmath/Mocca.jl --notes-file FILE`.
