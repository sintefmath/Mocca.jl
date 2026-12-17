#!/usr/bin/env python3
"""Helper for the release skill of Mocca.jl.

A release is a pull request from a branch release-X.Y.Z, made from origin/main,
whose description holds the release notes. Merging it makes the Release workflow
(.github/workflows/Release.yml) ask JuliaRegistrator to register the version;
TagBot then tags it and publishes the GitHub release. This script never touches
your checkout: it reads origin/main and builds the release commit on the side.

Subcommands (run from anywhere in the repo):
  status [X.Y.Z]                      checks, and the version to release
  generated-notes X.Y.Z               GitHub's list of merged pull requests since the last release
  open-pr X.Y.Z NOTES.md [--dry-run]  make release-X.Y.Z, push it and open the release PR
  wait-release-pr N                   wait for the release PR to merge; prints the merge commit
  wait-registrator SHA                wait for Registrator's reply; prints the General PR number
  wait-registry-pr N                  wait for the General PR to merge (exit 0), close (1) or block (3)
  wait-github-release X.Y.Z           wait for TagBot's GitHub release
"""
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

PACKAGE = "Mocca"
REGISTRY = "JuliaRegistries/General"
VERSIONS_PATH = f"{PACKAGE[0]}/{PACKAGE}/Versions.toml"
BASE = "main"
# Must match .github/scripts/release.py, which reads the notes back from the PR.
BEGIN = "<!-- BEGIN RELEASE NOTES -->"
END = "<!-- END RELEASE NOTES -->"


# ---------------------------------------------------------------- helpers

def run(*args, check=True, env=None, input=None):
    p = subprocess.run(args, capture_output=True, text=True, input=input,
                       env={**os.environ, **env} if env else None)
    if check and p.returncode != 0:
        sys.exit(f"error: {' '.join(args)} failed:\n{p.stderr.strip()}")
    return p.stdout.rstrip()


def gh_json(*args):
    out = run("gh", *args)
    return json.loads(out) if out else None


def repo_slug():
    url = run("git", "remote", "get-url", "origin")
    m = re.search(r"github\.com[:/](.+?)(?:\.git)?$", url)
    if not m:
        sys.exit(f"error: origin is not a GitHub remote: {url}")
    return m[1]


def parse(v):
    m = re.fullmatch(r"v?(\d+)\.(\d+)\.(\d+)", v.strip())
    if not m:
        sys.exit(f"error: '{v}' is not a version of the form X.Y.Z")
    return tuple(int(x) for x in m.groups())


def fmt(v):
    return ".".join(map(str, v))


def valid_next(latest):
    """The versions General's AutoMerge accepts after `latest` (no skipping)."""
    x, y, z = latest
    return {"patch": (x, y, z + 1), "minor": (x, y + 1, 0), "major": (x + 1, 0, 0)}


def is_breaking(latest, target):
    if target[0] != latest[0]:
        return True
    return latest[0] == 0 and target[1] != latest[1]


def registered_versions():
    out = run("gh", "api", "-H", "Accept: application/vnd.github.raw",
              f"repos/{REGISTRY}/contents/{VERSIONS_PATH}")
    return sorted(parse(v) for v in re.findall(r'^\["([^"]+)"\]', out, re.M))


def project_version(text):
    m = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M)
    if not m:
        sys.exit("error: no version in Project.toml")
    return parse(m[1])


def fetch():
    run("git", "fetch", "--quiet", "--tags", "origin", BASE)
    return run("git", "rev-parse", f"origin/{BASE}")


def version_tags():
    tags = run("git", "tag", "-l", "v*").split()
    return sorted((t for t in tags if re.fullmatch(r"v\d+\.\d+\.\d+", t)), key=parse)


def branch_name(target):
    return f"release-{fmt(target)}"


def say(key, value):
    print(f"{key}: {value}")


def check_release(version_arg):
    """Everything `status` and `open-pr` check. Returns (info, warnings, errors)."""
    errors, warnings = [], []
    slug = repo_slug()
    base = fetch()
    proj = project_version(run("git", "show", f"{base}:Project.toml"))
    versions = registered_versions()
    latest = versions[-1]
    tags = version_tags()
    latest_tag = tags[-1] if tags else None
    if latest_tag != f"v{fmt(latest)}":
        warnings.append(f"latest tag is {latest_tag} but General has {fmt(latest)}: "
                        "TagBot may not have tagged the last release")

    nxt = valid_next(latest)
    if version_arg:
        target = parse(version_arg)
        reason = "as asked"
        if proj > latest and proj != target:
            warnings.append(f"Project.toml on {BASE} already says {fmt(proj)}, which was "
                            f"never released; you asked for {fmt(target)}")
    elif proj > latest:
        target = proj
        reason = f"Project.toml on {BASE} already says {fmt(proj)}, which is not yet registered"
    else:
        target = nxt["patch"]
        reason = f"patch bump from the latest registered version {fmt(latest)}"

    if target in versions:
        errors.append(f"{fmt(target)} is already registered")
    elif target not in nxt.values():
        allowed = ", ".join(fmt(v) for v in nxt.values())
        errors.append(f"{fmt(target)} skips a version: after {fmt(latest)} General "
                      f"only auto-merges {allowed}")
    if target < proj:
        errors.append(f"{fmt(target)} is lower than the {fmt(proj)} in Project.toml on {BASE}")

    branch = branch_name(target)
    if run("git", "ls-remote", "--heads", "origin", branch):
        errors.append(f"branch {branch} already exists on GitHub")
    if run("git", "branch", "--list", branch):
        errors.append(f"local branch {branch} already exists: delete it first "
                      f"(git branch -D {branch})")
    for pr in gh_json("pr", "list", "-R", slug, "--state", "open", "--json",
                      "number,headRefName,url") or []:
        if pr["headRefName"].startswith("release-"):
            warnings.append(f"another release PR is open: {pr['url']}")
    for pr in gh_json("pr", "list", "-R", REGISTRY, "--state", "open", "--search",
                      f"{PACKAGE} in:title", "--json", "title,url") or []:
        if re.search(rf"\b{PACKAGE}\b", pr["title"]):
            warnings.append(f"open registry PR: {pr['title']} {pr['url']}")

    if subprocess.run(["git", "cat-file", "-e", f"{base}:.github/workflows/Release.yml"],
                      capture_output=True).returncode:
        warnings.append(f"there is no Release workflow on {BASE}: merging the release PR "
                        "will not register the version")
    tagbot = run("git", "show", f"{base}:.github/workflows/TagBot.yml", check=False)
    if "{{ custom }}" not in tagbot:
        warnings.append(f"TagBot.yml on {BASE} has no changelog template: the release "
                        "will get TagBot's default text, not the notes as written")

    runs = gh_json("run", "list", "-R", slug, "--commit", base, "--workflow", "ci.yml",
                   "--json", "status,conclusion,url") or []
    ci = f"{runs[0]['conclusion'] or runs[0]['status']} {runs[0]['url']}" if runs \
        else f"none (no CI run for {base[:7]})"

    info = {
        "repo": slug,
        "registered": ", ".join(fmt(v) for v in versions),
        "latest_registered": fmt(latest),
        "latest_tag": latest_tag,
        f"project_version_on_{BASE}": fmt(proj),
        "target": fmt(target),
        "reason": reason,
        "kind": next((k for k, v in nxt.items() if v == target), "invalid"),
        "breaking": "yes" if is_breaking(latest, target) else "no",
        "release_commit": "version bump" if proj != target else
                          f"empty (Project.toml on {BASE} already says {fmt(target)})",
        "branch": branch,
        "previous_tag": f"v{fmt(latest)}",
        "base": base,
        "ci_on_base": ci,
    }
    return info, warnings, errors


# ---------------------------------------------------------------- status

def cmd_status(args):
    info, warnings, errors = check_release(args.version)
    for k, v in info.items():
        say(k, v)
    for w in warnings:
        say("WARNING", w)
    for e in errors:
        say("ERROR", e)
    sys.exit(1 if errors else 0)


# ---------------------------------------------------------------- notes

def cmd_generated_notes(args):
    target = parse(args.version)
    latest = registered_versions()[-1]
    data = gh_json("api", f"repos/{repo_slug()}/releases/generate-notes",
                   "-f", f"tag_name=v{fmt(target)}",
                   "-f", f"target_commitish={fetch()}",
                   "-f", f"previous_tag_name=v{fmt(latest)}")
    print(data["body"])


def check_notes(notes, breaking):
    errors = []
    if not notes:
        errors.append("the release notes are empty")
    if "`````" in notes:
        errors.append("the notes contain five backticks in a row, which breaks "
                      "Registrator's fencing")
    if BEGIN in notes or END in notes:
        errors.append("the notes contain the release-notes markers themselves")
    if breaking and not re.search(r"breaking|changelog", notes, re.I):
        errors.append("this is a breaking release, and General's AutoMerge blocks it "
                      "unless the notes contain the word 'breaking' or 'changelog'")
    return errors


# ---------------------------------------------------------------- open-pr

def release_commit(base, target):
    """Make the release commit on top of `base` without touching the checkout:
    the version bump, or an empty commit if Project.toml already has `target`."""
    text = run("git", "show", f"{base}:Project.toml")
    if project_version(text) == target:
        return run("git", "commit-tree", f"{base}^{{tree}}", "-p", base,
                   "-m", f"Release {fmt(target)}")
    new = re.sub(r'^(version\s*=\s*)"[^"]+"', rf'\g<1>"{fmt(target)}"', text,
                 count=1, flags=re.M)
    mode = run("git", "ls-tree", base, "Project.toml").split()[0]
    with tempfile.TemporaryDirectory() as tmp:
        env = {"GIT_INDEX_FILE": str(Path(tmp) / "index")}
        run("git", "read-tree", base, env=env)
        blob = run("git", "hash-object", "-w", "--stdin", input=new + "\n")
        run("git", "update-index", "--cacheinfo", f"{mode},{blob},Project.toml", env=env)
        tree = run("git", "write-tree", env=env)
    return run("git", "commit-tree", tree, "-p", base,
               "-m", f"Bump version to {fmt(target)}")


def pr_body(target, notes, empty):
    change = (f"It holds one empty commit, since `Project.toml` on `{BASE}` already "
              f"says {fmt(target)}." if empty else
              f"It only sets `version = \"{fmt(target)}\"` in `Project.toml`.")
    return f"""Merging this pull request releases **{PACKAGE} {fmt(target)}**. {change}

**What merging does:** the Release workflow asks JuliaRegistrator to register the merge commit in Julia's General registry. Once General merges the registration (about 20 minutes, if its checks pass), TagBot tags `v{fmt(target)}` and publishes a GitHub release with the release notes below.

**Release notes:** edit them in this description, between the `BEGIN RELEASE NOTES` and `END RELEASE NOTES` markers (you see them when you edit). The Release workflow's `check` job checks the version and the notes again after every edit.

---

{BEGIN}
{notes}
{END}
"""


def cmd_open_pr(args):
    info, warnings, errors = check_release(args.version)
    target = parse(info["target"])
    notes = Path(args.notes).read_text().strip()
    errors += check_notes(notes, info["breaking"] == "yes")
    for w in warnings:
        say("WARNING", w)
    if errors:
        for e in errors:
            say("ERROR", e)
        sys.exit(1)

    base, branch, slug = info["base"], info["branch"], info["repo"]
    commit = release_commit(base, target)
    empty = run("git", "rev-parse", f"{commit}^{{tree}}") == \
        run("git", "rev-parse", f"{base}^{{tree}}")
    body = pr_body(target, notes, empty)
    title = f"Release {PACKAGE} {fmt(target)}"

    if args.dry_run:
        out = Path(tempfile.mkdtemp()) / "pr-body.md"
        out.write_text(body)
        say("dry_run", "nothing was pushed or opened")
        say("branch", f"{branch} (not created)")
        say("title", title)
        say("body", out)
        print(run("git", "show", "--stat", "--format=commit %h %s%nparent %p", commit))
        return

    run("git", "branch", branch, commit)
    run("git", "push", "--quiet", "origin", f"{branch}:refs/heads/{branch}")
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False) as f:
        f.write(body)
    url = run("gh", "pr", "create", "-R", slug, "--base", BASE, "--head", branch,
              "--title", title, "--body-file", f.name)
    Path(f.name).unlink()
    say("branch", branch)
    say("commit", commit)
    say("pr", url)


# ---------------------------------------------------------------- waiting

def poll(seconds, timeout, step):
    deadline = time.time() + timeout
    while time.time() < deadline:
        result = step()
        if result is not None:
            return result
        time.sleep(seconds)
    return None


def cmd_wait_release_pr(args):
    slug = repo_slug()

    def step():
        pr = gh_json("pr", "view", args.pr, "-R", slug, "--json",
                     "state,mergeCommit,url")
        return pr if pr["state"] in ("MERGED", "CLOSED") else None

    pr = poll(120, 7 * 24 * 3600, step)
    if pr is None:
        sys.exit("error: the release PR was not merged within 7 days")
    if pr["state"] == "CLOSED":
        say("closed", pr["url"])
        sys.exit(1)
    say("merge_commit", pr["mergeCommit"]["oid"])


def cmd_wait_registrator(args):
    # A full SHA may not be fetched locally yet; resolve anything shorter with git.
    sha = args.sha if re.fullmatch(r"[0-9a-f]{40}", args.sha) else \
        run("git", "rev-parse", args.sha)
    slug = repo_slug()

    def step():
        comments = gh_json("api", f"repos/{slug}/commits/{sha}/comments") or []
        ours = [c for c in comments if "@JuliaRegistrator register" in c["body"]]
        if not ours:
            return None
        last = ours[-1]["created_at"]
        replies = [c for c in comments if c["user"]["login"] == "JuliaRegistrator"
                   and c["created_at"] >= last]
        return replies[-1]["body"] if replies else None

    body = poll(30, 30 * 60, step)
    if body is None:
        sys.exit(f"error: no reply from JuliaRegistrator on {sha[:7]} after 30 minutes; "
                 "check the Release workflow's register job")
    print(body)
    m = re.search(rf"{REGISTRY}/pull/(\d+)|{REGISTRY}/(\d+)", body)
    if not m:
        sys.exit("error: Registrator's reply has no registry PR (see above)")
    say("registry_pr", m[1] or m[2])


def automerge_status(pr):
    comments = gh_json("api", f"repos/{REGISTRY}/issues/{pr}/comments") or []
    am = [c["body"] for c in comments if "AutoMerge" in c["body"]
          and c["user"]["login"] == "github-actions[bot]"]
    return am[-1] if am else None


def cmd_wait_registry_pr(args):
    pr = args.pr
    seen = {"status": None}

    def step():
        info = gh_json("pr", "view", pr, "-R", REGISTRY, "--json", "state,mergedAt,url")
        if info["state"] == "MERGED":
            return ("merged", info)
        if info["state"] == "CLOSED":
            return ("closed", info)
        status = automerge_status(pr)
        if status and status != seen["status"]:
            seen["status"] = status
            ok = re.search(r"are all met|scheduled to be merged", status)
            print(time.strftime("%H:%M"), "AutoMerge:", "all met" if ok else "NOT met",
                  flush=True)
            if not ok:
                return ("blocked", status)
        return None

    result = poll(60, 3 * 3600, step)
    if result is None:
        sys.exit("error: the registry PR neither merged nor closed in 3 hours")
    kind, info = result
    if kind == "merged":
        say("merged", info["mergedAt"])
        say("url", info["url"])
        sys.exit(0)
    if kind == "closed":
        say("closed", info["url"])
        sys.exit(1)
    print(info)
    sys.exit(3)


def cmd_wait_github_release(args):
    tag = f"v{fmt(parse(args.version))}"
    slug = repo_slug()

    def step():
        p = subprocess.run(["gh", "release", "view", tag, "-R", slug, "--json",
                            "url,name,body"], capture_output=True, text=True)
        return json.loads(p.stdout) if p.returncode == 0 else None

    rel = poll(60, 90 * 60, step)
    if rel is None:
        sys.exit(f"error: TagBot has not created {tag} after 90 minutes; "
                 f"try `gh workflow run TagBot.yml -R {slug}`")
    say("url", rel["url"])
    say("name", rel["name"])
    print("---- body ----")
    print(rel["body"])


# ---------------------------------------------------------------- main

def main():
    import argparse
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("status"); s.add_argument("version", nargs="?")
    s.set_defaults(f=cmd_status)
    s = sub.add_parser("generated-notes"); s.add_argument("version")
    s.set_defaults(f=cmd_generated_notes)
    s = sub.add_parser("open-pr"); s.add_argument("version"); s.add_argument("notes")
    s.add_argument("--dry-run", action="store_true"); s.set_defaults(f=cmd_open_pr)
    s = sub.add_parser("wait-release-pr"); s.add_argument("pr")
    s.set_defaults(f=cmd_wait_release_pr)
    s = sub.add_parser("wait-registrator"); s.add_argument("sha")
    s.set_defaults(f=cmd_wait_registrator)
    s = sub.add_parser("wait-registry-pr"); s.add_argument("pr")
    s.set_defaults(f=cmd_wait_registry_pr)
    s = sub.add_parser("wait-github-release"); s.add_argument("version")
    s.set_defaults(f=cmd_wait_github_release)
    args = p.parse_args()
    args.f(args)


if __name__ == "__main__":
    main()
