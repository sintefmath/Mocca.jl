#!/usr/bin/env python3
"""Check and register Mocca releases made through release pull requests.

A release pull request comes from a branch named release-X.Y.Z, sets
`version = "X.Y.Z"` in Project.toml, and holds the release notes in its
description, between the two markers below. Used by .github/workflows/Release.yml:

  release.py check PR      check a release pull request before it is merged
  release.py register PR   once it is merged, ask JuliaRegistrator to register
                           the merge commit with the release notes

Needs the gh CLI with GH_TOKEN set, and GITHUB_REPOSITORY (owner/name).
"""
import json
import os
import re
import subprocess
import sys
import tempfile

PACKAGE = "Mocca"
REGISTRY = "JuliaRegistries/General"
BEGIN = "<!-- BEGIN RELEASE NOTES -->"
END = "<!-- END RELEASE NOTES -->"


def gh(*args):
    p = subprocess.run(["gh", *args], capture_output=True, text=True)
    if p.returncode != 0:
        fail([f"gh {' '.join(args[:3])} failed: {p.stderr.strip()}"])
    return p.stdout


def api(path, raw=False):
    if raw:
        return gh("api", "-H", "Accept: application/vnd.github.raw", path)
    return json.loads(gh("api", path))


def fail(errors):
    for e in errors:
        print(f"::error::{e}")
    sys.exit(1)


def parse(v):
    m = re.fullmatch(r"v?(\d+)\.(\d+)\.(\d+)", v.strip())
    return tuple(int(x) for x in m.groups()) if m else None


def fmt(v):
    return ".".join(map(str, v))


def registered_versions():
    text = api(f"repos/{REGISTRY}/contents/{PACKAGE[0]}/{PACKAGE}/Versions.toml", raw=True)
    return sorted(parse(v) for v in re.findall(r'^\["([^"]+)"\]', text, re.M))


def project_version(repo, sha):
    text = api(f"repos/{repo}/contents/Project.toml?ref={sha}", raw=True)
    m = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M)
    return parse(m[1]) if m else None


def release_notes(body):
    """The text between the markers, or None if a marker is missing."""
    body = (body or "").replace("\r\n", "\n")
    m = re.search(re.escape(BEGIN) + r"(.*?)" + re.escape(END), body, re.S)
    return m[1].strip() if m else None


def validate(repo, pr, sha):
    """Check a release pull request against the commit `sha`.
    Returns the version, the release notes and a list of errors."""
    errors = []
    m = re.fullmatch(r"release-(\d+\.\d+\.\d+)", pr["head"]["ref"])
    if not m:
        return None, None, [f"branch '{pr['head']['ref']}' is not named release-X.Y.Z"]
    version = parse(m[1])

    proj = project_version(repo, sha)
    if proj != version:
        errors.append(f"Project.toml at {sha[:7]} says version "
                      f"{fmt(proj) if proj else '(none)'}, not {fmt(version)}")

    versions = registered_versions()
    latest = versions[-1]
    x, y, z = latest
    allowed = [(x, y, z + 1), (x, y + 1, 0), (x + 1, 0, 0)]
    if version in versions:
        errors.append(f"{PACKAGE} {fmt(version)} is already registered")
    elif version not in allowed:
        errors.append(f"{fmt(version)} does not follow {fmt(latest)}: General only "
                      f"auto-merges {', '.join(fmt(v) for v in allowed)}")
    breaking = version[0] != x or (x == 0 and version[1] != y)

    notes = release_notes(pr["body"])
    if notes is None:
        errors.append(f"the description has no release notes between {BEGIN} and {END}")
    elif not notes:
        errors.append("the release notes are empty")
    else:
        if "`````" in notes:
            errors.append("the release notes contain five backticks in a row, "
                          "which breaks Registrator's fencing")
        if breaking and not re.search(r"breaking|changelog", notes, re.I):
            errors.append(f"{fmt(version)} is a breaking release, and General's AutoMerge "
                          "blocks it unless the release notes contain the word "
                          "'breaking' or 'changelog'")
    return version, notes, errors


def summary(text):
    path = os.environ.get("GITHUB_STEP_SUMMARY")
    if path:
        with open(path, "a") as f:
            f.write(text + "\n")


def cmd_check(repo, number):
    pr = api(f"repos/{repo}/pulls/{number}")
    version, notes, errors = validate(repo, pr, pr["head"]["sha"])
    if errors:
        fail(errors)
    print(f"Release {PACKAGE} {fmt(version)}: ready to merge.")
    summary(f"## Release notes for {PACKAGE} {fmt(version)}\n\n{notes}")


def cmd_register(repo, number):
    pr = api(f"repos/{repo}/pulls/{number}")
    default = api(f"repos/{repo}")["default_branch"]
    if not pr["merged"]:
        fail([f"pull request #{number} is not merged"])
    if pr["base"]["ref"] != default:
        fail([f"pull request #{number} was merged into {pr['base']['ref']}, not {default}"])
    if (pr["head"]["repo"] or {}).get("full_name") != repo:
        fail([f"pull request #{number} comes from another repository"])
    sha = pr["merge_commit_sha"]
    status = api(f"repos/{repo}/compare/{sha}...{default}")["status"]
    if status not in ("ahead", "identical"):
        fail([f"the merge commit {sha[:7]} is not on {default}"])

    version, notes, errors = validate(repo, pr, sha)
    if errors:
        fail(errors)

    body = f"@JuliaRegistrator register\n\nRelease notes:\n\n{notes}\n"
    with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False) as f:
        f.write(body)
    comment = json.loads(gh("api", f"repos/{repo}/commits/{sha}/comments",
                            "-F", f"body=@{f.name}"))
    os.unlink(f.name)
    print(f"Asked JuliaRegistrator to register {PACKAGE} {fmt(version)}: "
          f"{comment['html_url']}")
    gh("api", f"repos/{repo}/issues/{number}/comments", "-f",
       f"body=Asked JuliaRegistrator to register {PACKAGE} {fmt(version)} from "
       f"{sha[:7]}: {comment['html_url']}. Once General merges the registration, "
       f"TagBot tags v{fmt(version)} and publishes the release.")
    summary(f"Asked JuliaRegistrator to register {PACKAGE} {fmt(version)}: "
            f"{comment['html_url']}")


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ("check", "register"):
        sys.exit(__doc__)
    repo = os.environ["GITHUB_REPOSITORY"]
    {"check": cmd_check, "register": cmd_register}[sys.argv[1]](repo, sys.argv[2])


if __name__ == "__main__":
    main()
