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

# One root for every fixture, removed on exit so a failed run leaves nothing
# behind. `mktemp -d` honours TMPDIR, so the root follows whatever the caller
# set; the fixtures themselves are placed under this root rather than by
# consulting TMPDIR again, which is what keeps them inside it.
root=$(mktemp -d) || {
  echo "cannot create the suite's temporary root" >&2
  exit 1
}
trap 'rm -rf "$root"' EXIT

# Sets $d to a fixture repository with an origin/main base. It assigns a
# variable rather than printing, so no caller has to capture its output: the
# hook this suite installs writes to stdout, and a command substitution would
# fold that text into the path.
new_repo() {
  local remote
  d=$(mktemp -d -p "$root") || return 1
  remote=$d/remote.git
  {
    git init -q --bare "$remote"
    git init -q -b main "$d/w"
    git -C "$d/w" config user.email test@example.invalid
    git -C "$d/w" config user.name "check-format test"
    git -C "$d/w" remote add origin "$remote"
    printf 'base <- 1\n' >"$d/w/base.R"
    cp "$here/../../../../air.toml" "$d/w/air.toml" 2>/dev/null || :
    git -C "$d/w" add -A
    git -C "$d/w" commit -q -m base
    # The base push happens before the hook is installed, so the fixture's own
    # setup is never the thing under test.
    git -C "$d/w" push -q origin main
    git -C "$d/w" config core.hooksPath "$hooks"
  } >/dev/null 2>&1
}

# A fixture outside the suite's own root is not a failed case but a bug in this
# file: the cases below redirect into "$w/..." and run `git add`, so such a path
# writes into whatever repository the suite was launched from. Returns
# non-zero; the caller turns that into a stop, which is why `mk` is never
# called through a command substitution.
assert_under_root() {
  case $1 in
  "$root"/*) return 0 ;;
  *)
    printf 'fixture path is not under the suite root %s: %q\n' "$root" "$1" >&2
    return 1
    ;;
  esac
}

# Sets $d and $w. Called plainly, never as $(mk): `exit` inside a command
# substitution leaves only the subshell, so the guard below would fail one case
# while the rest of the run carried on with a bad path.
mk() {
  new_repo || {
    echo "fixture creation failed" >&2
    exit 1
  }
  assert_under_root "$d" || exit 1
  [ -d "$d/w" ] && [ -d "$d/remote.git" ] || {
    printf 'fixture is incomplete: %q\n' "$d" >&2
    exit 1
  }
  w=$d/w
}

echo "check-format.sh"

# 1. A formatted change passes.
mk
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "formatted committed file passes" 0 $?
:

# 2. An unformatted change fails.
mk
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "unformatted committed file fails" 1 $?
:

# 3. The defect the first version shipped: committed badly, then formatted in
#    the working tree without committing. The commit is still what gets pushed.
mk
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
printf '%s' "$formatted" >"$w/model.R"
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "bad commit with a formatted working tree still fails" 1 $?
:

# 4. And the reverse: a clean commit is not condemned by a dirty tree.
mk
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
printf '%s' "$unformatted" >"$w/model.R"
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "good commit with an unformatted working tree passes" 0 $?
:

# 5. Run from a subdirectory: paths from git diff are root-relative.
mk
mkdir -p "$w/sub/deeper"
printf '%s' "$unformatted" >"$w/sub/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w/sub/deeper" && bash "$check" >/dev/null 2>&1)
expect_status "still fails when run from a subdirectory" 1 $?
:

# 6. The bad file is in the FIRST of two commits, so a check that looked only
#    at HEAD~1..HEAD would miss it.
mk
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m first
printf 'notes\n' >"$w/notes.txt"
git -C "$w" add -A && git -C "$w" commit -q -m second
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "bad file in an earlier commit of the range fails" 1 $?
:

# 7. An unformatted file already on the base is not the branch's problem.
d=$(mktemp -d -p "$root")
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
:

# 8. Awkward names: a space, and a leading dash that must not be read as a flag.
mk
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
:

# 9. A file air cannot parse is an environment failure, not "unformatted":
#    telling the author to run `air format` on it sends them in a circle.
mk
printf '%s' "$unparseable" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && bash "$check" 2>&1) )
expect_status "a parse error is an environment failure" 3 $?
expect_match "the parse-error message says so" "parse error" "$out"
:

# 10. A base ref that does not exist must not read as "nothing to check".
mk
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && bash "$check" nosuchref 2>&1) )
expect_status "a bad base ref is an environment failure" 3 $?
expect_match "the bad-ref message names the ref" "nosuchref" "$out"
:

# 11. A local `main` must not stand in for `origin/main` when a remote exists.
mk
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" checkout -q main
git -C "$w" merge -q --no-edit task
git -C "$w" checkout -q task
(cd "$w" && bash "$check" >/dev/null 2>&1)
expect_status "compares against origin/main, not a local main that moved" 1 $?
:

# 12. Missing air: an environment failure with a message that names air, since
#     other refusals also exit 3.
airless=$(mktemp -d -p "$root")/bin
mkdir -p "$airless"
for tool in bash sh git tar mktemp rm dirname cat printf; do
  src=$(command -v "$tool" 2>/dev/null) || continue
  ln -sf "$src" "$airless/$tool"
done
mk
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
out=$( (cd "$w" && PATH=$airless "$BASH" "$check" 2>&1) )
expect_status "air missing is an environment failure" 3 $?
expect_match "the air-missing message names air" "air is not on PATH" "$out"
:

# 13. Outside a repository.
outside=$(mktemp -d -p "$root")
(cd "$outside" && bash "$check" >/dev/null 2>&1)
expect_status "outside a git repository is an environment failure" 3 $?

echo "the suite's own fixtures"

# 14. TMPDIR under the home folder is how sessions on this machine are told to
#     set it, and a guard that only accepted /tmp rejected every fixture there.
#     Fixtures are placed under the suite root, so TMPDIR at call time is
#     irrelevant; this asserts that rather than assuming it.
elsewhere=$(mktemp -d -p "$root")
(
  TMPDIR=$elsewhere
  export TMPDIR
  mk
  assert_under_root "$d"
) >/dev/null 2>&1
expect_status "a fixture is accepted with TMPDIR pointed elsewhere" 0 $?

# 15. And a path outside the root stops the run rather than failing one case.
out=$( (assert_under_root /nonexistent/elsewhere && echo REACHED) 2>&1 )
expect_status "a path outside the root is refused" 1 $?
expect_match "the refusal names the root" "$root" "$out"
case $out in
*REACHED*) bad "a refused path must not continue" ;;
*) ok "a refused path does not continue" ;;
esac

echo "hooks/pre-push, driven by a real git push"

# 14. A real push of an unformatted branch is refused.
mk
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q origin task >/dev/null 2>&1
expect_status "push of an unformatted branch is refused" 1 $?
:

# 15. A real push of a formatted branch succeeds.
mk
git -C "$w" checkout -q -b task
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q origin task >/dev/null 2>&1
expect_status "push of a formatted branch succeeds" 0 $?
:

# 16. Pushing one branch while HEAD sits on another: the pushed ref is what
#     matters, not HEAD.
mk
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" checkout -q main
git -C "$w" push -q origin task:other >/dev/null 2>&1
expect_status "pushing a bad branch from a clean HEAD is refused" 1 $?
:

# 17. Deleting a remote branch is not a code push and must not be refused,
#     even from a branch that would fail.
mk
git -C "$w" checkout -q -b task
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q origin task >/dev/null 2>&1
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m "now unformatted"
git -C "$w" push -q origin --delete task >/dev/null 2>&1
expect_status "deleting a remote branch is allowed" 0 $?
:

# 18. A tag push names commits that reached a branch through their own push.
mk
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" tag v1
git -C "$w" push -q origin v1 >/dev/null 2>&1
expect_status "a tag push is allowed" 0 $?
:

# 19. Only the commits a push adds are in scope: a branch already on the remote
#     carrying an old unformatted file is not re-judged.
mk
git -C "$w" checkout -q -b task
printf '%s' "$unformatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
git -C "$w" push -q --no-verify origin task >/dev/null 2>&1
printf 'notes\n' >"$w/notes.txt"
git -C "$w" add -A && git -C "$w" commit -q -m "add notes only"
git -C "$w" push -q origin task >/dev/null 2>&1
expect_status "a follow-up push is judged on its own commits" 0 $?
:

# 20. "Could not check" is a refusal, through the hook as well.
mk
git -C "$w" checkout -q -b task
printf '%s' "$formatted" >"$w/model.R"
git -C "$w" add -A && git -C "$w" commit -q -m work
(cd "$w" && PATH=$airless "$BASH" "$hooks/pre-push" origin "$d/remote.git" \
  <<<"refs/heads/task $(git -C "$w" rev-parse HEAD) refs/heads/task 0000000000000000000000000000000000000000" \
  >/dev/null 2>&1)
expect_status "hook refuses when the check cannot run" 1 $?
:

# 21. A deletion line is skipped even when air is missing, so an unrelated
#     deletion is never blocked by this gate's environment.
mk
(cd "$w" && PATH=$airless "$BASH" "$hooks/pre-push" origin "$d/remote.git" \
  <<<"refs/heads/task 0000000000000000000000000000000000000000 refs/heads/task $(git -C "$w" rev-parse HEAD)" \
  >/dev/null 2>&1)
expect_status "a deletion line is skipped without air" 0 $?
:

if [ "$fails" -ne 0 ]; then
  printf '\n%d check(s) failed\n' "$fails" >&2
  exit 1
fi
echo
echo "all checks passed"
