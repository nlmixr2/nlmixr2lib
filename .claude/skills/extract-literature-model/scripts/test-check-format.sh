#!/usr/bin/env bash
# Known-answer tests for check-format.sh and the pre-push hook.
#
# Each case builds a throwaway repository, and the push cases add a bare remote
# and drive a real `git push`, so the hook is exercised through git's own stdin
# protocol rather than by calling it with an invented argument list.
#
#   bash .claude/skills/extract-literature-model/scripts/test-check-format.sh
#
# Exits 1 if any expectation fails. air is required: without it most of these
# assert nothing, and a run that silently checks less than it claims is how a
# gate passes while broken.
set -uo pipefail

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
check=$here/check-format.sh
hooks=$here/hooks

fails=0
ok() { printf '  ok   %s\n' "$1"; }
bad() {
  printf '  FAIL %s\n' "$1" >&2
  fails=$((fails + 1))
}

expect_status() {
  local label=$1 expected=$2 actual=$3
  if [ "$actual" -eq "$expected" ]; then
    ok "$label (exit $actual)"
  else
    bad "$label: expected exit $expected, got $actual"
  fi
}

expect_match() {
  local label=$1 needle=$2 haystack=$3
  case $haystack in
  *"$needle"*) ok "$label" ;;
  *) bad "$label: output did not mention '$needle'" ;;
  esac
}

command -v air >/dev/null 2>&1 || {
  echo "air is not on PATH; install the version CI pins before running these tests" >&2
  echo "  curl -LsSf https://github.com/posit-dev/air/releases/download/0.11.0/air-installer.sh | sh" >&2
  exit 1
}

formatted='foo <- function() {
  x <- 1
  x + 1
}
'
unformatted='foo<-function(){
x<-1
      x+1
}
'
unparseable='foo <- function( {
'

# A repository with an origin/main base. Prints its path, and ONLY its path:
# every command here is silenced because the hook this suite installs writes to
# stdout, and a command substitution would otherwise capture that text into the
# directory name.
new_repo() {
  local dir remote
  dir=$(mktemp -d)
  remote=$dir/remote.git
  {
    git init -q --bare "$remote"
    git init -q -b main "$dir/w"
    git -C "$dir/w" config user.email test@example.invalid
    git -C "$dir/w" config user.name "check-format test"
    git -C "$dir/w" remote add origin "$remote"
    printf 'base <- 1\n' >"$dir/w/base.R"
    cp "$here/../../../../air.toml" "$dir/w/air.toml" 2>/dev/null || :
    git -C "$dir/w" add -A
    git -C "$dir/w" commit -q -m base
    # The base push happens before the hook is installed, so the fixture's own
    # setup is never the thing under test.
    git -C "$dir/w" push -q origin main
    git -C "$dir/w" config core.hooksPath "$hooks"
  } >/dev/null 2>&1
  printf '%s' "$dir"
}

# Every fixture goes through this, because the cost of a bad fixture path is
# not a failed test: the cases below redirect into "$w/..." and run `git add`,
# so a path that is not a temporary directory writes into whatever repository
# the suite was launched from. An earlier version of new_repo let the hook's
# stdout into the captured path and did exactly that -- junk files and a commit
# in a real worktree. A fixture that is not under a temp directory is a bug in
# this file, so it stops the run rather than failing one case.
mk() {
  local d
  d=$(new_repo)
  case $d in
  /tmp/* | /var/tmp/*) ;;
  *)
    printf 'fixture path is not under a temp directory: %q\n' "$d" >&2
    exit 1
    ;;
  esac
  [ -d "$d/w" ] && [ -d "$d/remote.git" ] || {
    printf 'fixture is incomplete: %q\n' "$d" >&2
    exit 1
  }
  printf '%s' "$d"
}

echo "check-format.sh"

# 1. A formatted change passes.
d=$(mk); w=$d/w
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "formatted committed file passes" 0 $?
rm -rf "$d"

# 2. An unformatted change fails.
d=$(mk); w=$d/w
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "unformatted committed file fails" 1 $?
rm -rf "$d"

# 3. The defect the first version shipped: committed badly, then formatted in
#    the working tree without committing. The commit is still what gets pushed.
d=$(mk); w=$d/w
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
printf '%s' "$formatted" >"$w/model.R"
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "bad commit with a formatted working tree still fails" 1 $?
rm -rf "$d"

# 4. And the reverse: a clean commit is not condemned by a dirty tree.
d=$(mk); w=$d/w
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
printf '%s' "$unformatted" >"$w/model.R"
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "good commit with an unformatted working tree passes" 0 $?
rm -rf "$d"

# 5. Run from a subdirectory: paths from git diff are root-relative.
d=$(mk); w=$d/w
mkdir -p "$w/sub/deeper"
printf '%s' "$unformatted" >"$w/sub/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w/sub/deeper" && bash "$check" >/dev/null 2>&1)
expect_status "still fails when run from a subdirectory" 1 $?
rm -rf "$d"

# 6. The bad file is in the FIRST of two commits, so a check that looked only
#    at HEAD~1..HEAD would miss it.
d=$(mk); w=$d/w
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m first
printf 'notes\n' >"$w/notes.txt"
git -C "$w" add -A && git -C "$w" commit -q -m second
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "bad file in an earlier commit of the range fails" 1 $?
rm -rf "$d"

# 7. An unformatted file already on the base is not the branch's problem.
d=$(mktemp -d)
git init -q -b main "$d/w"
git -C "$d/w" config user.email test@example.invalid
git -C "$d/w" config user.name "check-format test"
printf '%s' "$unformatted" >"$d/w/legacy.R"
git -C "$d/w" add -A && git -C "$d/w" commit -q -m "unformatted legacy file"
git -C "$d/w" checkout -q -b task
printf 'notes\n' >"$d/w/notes.txt"
git -C "$d/w" add -A && git -C "$d/w" commit -q -m "change no R files"
(cd "$d/w" && bash "$check" >/dev/null 2>&1)
expect_status "pre-existing unformatted file on the base is not flagged" 0 $?
rm -rf "$d"

# 8. Awkward names: a space, and a leading dash that must not be read as a flag.
d=$(mk); w=$d/w
printf '%s' "$unformatted" >"$w/-m.R"
printf '%s' "$unformatted" >"$w/a file.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && bash "$check" 2>&1) )
expect_status "a leading dash and a space in names still fail" 1 $?
# Assert the property rather than the spelling: run the command the message
# tells the author to run, and require that it actually formats both files.
# `%q` escaping alone is not enough -- without a `--` separator air reads
# `-m.R` as an option and the pasted command formats nothing, exiting 2.
suggestion=$(printf '%s\n' "$out" | sed -n 's/^ *\(air format .*\)$/\1/p' | head -1)
if [ -z "$suggestion" ]; then
  bad "the message prints a fix command"
else
  ok "the message prints a fix command"
  (cd "$w" && eval "$suggestion" >/dev/null 2>&1)
  expect_status "the printed fix command runs cleanly on awkward names" 0 $?
  # Formatting alone must NOT clear the check -- the commit is what gets
  # pushed. This pins the message's wording ("then commit the change") to the
  # gate's actual semantics.
  (cd "$w" && bash "$check" >/dev/null 2>&1)
  expect_status "formatting without committing still fails" 1 $?
  git -C "$w" commit -qam "format" >/dev/null 2>&1
  (cd "$w" && bash "$check" >/dev/null 2>&1)
  expect_status "committing the formatting clears the check" 0 $?
fi
rm -rf "$d"

# 9. A file air cannot parse is an environment failure, not "unformatted":
#    telling the author to run `air format` on it sends them in a circle.
d=$(mk); w=$d/w
printf '%s' "$unparseable" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && bash "$check" 2>&1) )
expect_status "a parse error is an environment failure" 3 $?
expect_match "the parse-error message says so" "parse error" "$out"
rm -rf "$d"

# 10. A base ref that does not exist must not read as "nothing to check".
d=$(mk); w=$d/w
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && bash "$check" nosuchref 2>&1) )
expect_status "a bad base ref is an environment failure" 3 $?
expect_match "the bad-ref message names the ref" "nosuchref" "$out"
rm -rf "$d"

# 11. A local `main` must not stand in for `origin/main` when a remote exists.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" checkout -q main
git -C "$w" merge -q --no-edit task
git -C "$w" checkout -q task
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "compares against origin/main, not a local main that moved" 1 $?
rm -rf "$d"

# 12. Missing air: an environment failure with a message that names air, since
#     other refusals also exit 3.
airless=$(mktemp -d)/bin
mkdir -p "$airless"
for tool in bash sh git tar mktemp rm dirname cat printf; do
  src=$(command -v "$tool" 2>/dev/null) || continue
  ln -sf "$src" "$airless/$tool"
done
d=$(mk); w=$d/w
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && PATH=$airless "$BASH" "$check" 2>&1) )
expect_status "air missing is an environment failure" 3 $?
expect_match "the air-missing message names air" "air is not on PATH" "$out"
rm -rf "$d"

# 13. Outside a repository.
outside=$(mktemp -d)
(cd "$outside" && bash "$check" >/dev/null 2>&1)
expect_status "outside a git repository is an environment failure" 3 $?
rm -rf "$outside"

echo "hooks/pre-push, driven by a real git push"

# 14. A real push of an unformatted branch is refused.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q origin task >/dev/null 2>&1
expect_status "push of an unformatted branch is refused" 1 $?
rm -rf "$d"

# 15. A real push of a formatted branch succeeds.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q origin task >/dev/null 2>&1
expect_status "push of a formatted branch succeeds" 0 $?
rm -rf "$d"

# 16. Pushing one branch while HEAD sits on another: the pushed ref is what
#     matters, not HEAD.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" checkout -q main
git -C "$w" push -q origin task:other >/dev/null 2>&1
expect_status "pushing a bad branch from a clean HEAD is refused" 1 $?
rm -rf "$d"

# 17. Deleting a remote branch is not a code push and must not be refused,
#     even from a branch that would fail.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q origin task >/dev/null 2>&1
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m "now unformatted"
git -C "$w" push -q origin --delete task >/dev/null 2>&1
expect_status "deleting a remote branch is allowed" 0 $?
rm -rf "$d"

# 18. A tag push names commits that reached a branch through their own push.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" tag v1
git -C "$w" push -q origin v1 >/dev/null 2>&1
expect_status "a tag push is allowed" 0 $?
rm -rf "$d"

# 19. Only the commits a push adds are in scope: a branch already on the remote
#     carrying an old unformatted file is not re-judged.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q --no-verify origin task >/dev/null 2>&1
printf 'notes\n' >"$w/notes.txt"
git -C "$w" add -A && git -C "$w" commit -q -m "add notes only"
git -C "$w" push -q origin task >/dev/null 2>&1
expect_status "a follow-up push is judged on its own commits" 0 $?
rm -rf "$d"

# 20. "Could not check" is a refusal, through the hook as well.
d=$(mk); w=$d/w
git -C "$w" checkout -q -b task
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w" && PATH=$airless "$BASH" "$hooks/pre-push" origin "$d/remote.git" \
  <<<"refs/heads/task $(git -C "$w" rev-parse HEAD) refs/heads/task 0000000000000000000000000000000000000000" \
  >/dev/null 2>&1)
expect_status "hook refuses when the check cannot run" 1 $?
rm -rf "$d"

# 21. A deletion line is skipped even when air is missing, so an unrelated
#     deletion is never blocked by this gate's environment.
d=$(mk); w=$d/w
(cd "$w" && PATH=$airless "$BASH" "$hooks/pre-push" origin "$d/remote.git" \
  <<<"refs/heads/task 0000000000000000000000000000000000000000 refs/heads/task $(git -C "$w" rev-parse HEAD)" \
  >/dev/null 2>&1)
expect_status "a deletion line is skipped without air" 0 $?
rm -rf "$d" "$(dirname "$airless")"

if [ "$fails" -ne 0 ]; then
  printf '\n%d check(s) failed\n' "$fails" >&2
  exit 1
fi
echo
echo "all checks passed"
