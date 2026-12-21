#!/usr/bin/env bash
# Bump snowdrop's version, commit, tag v<version> and push; with --bioconda, also
# update the bioconda recipe on a new branch of the bioconda-recipes fork and push it.
set -euo pipefail

die() {
    echo "error: $*" >&2
    exit 1
}

usage() {
    cat <<'EOF'
Usage:
  ./bump_and_publish.sh <version> [--bioconda] [--test] [--dry-run]

Options:
  --bioconda  After the tag is pushed, update recipes/snowdrop/meta.yaml (version,
              sha256 of the new GitHub tarball, build number 0) on a new branch
              bump-snowdrop-<version> of the bioconda-recipes checkout, commit and push
              it to your fork, and print the link to open the pull request.
              Checkout: ../bioconda-recipes, or set BIOCONDA_RECIPES=<path>.
  --test      Run tests/run_tests.sh quick before committing (needs snowdrop_data).
  --dry-run   Show what would be done without changing files, committing, tagging,
              pushing or touching the bioconda checkout.
  -h, --help  Show this help message.

Note: bioconda's autobump bot may also open a version-bump PR on its own after a
new tag. Use one or the other; the bot does not update the subproject sources.
EOF
}

print_cmd() {
    printf '+'
    printf ' %q' "$@"
    printf '\n'
}

run() {
    print_cmd "$@"
    if [[ "$DRY_RUN" == true ]]; then
        return 0
    fi
    "$@"
}

VERSION=""
BIOCONDA=false
TEST=false
DRY_RUN=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --bioconda) BIOCONDA=true ;;
        --test) TEST=true ;;
        --dry-run) DRY_RUN=true ;;
        -h|--help) usage; exit 0 ;;
        -*) die "unknown option: $1" ;;
        *)
            [[ -n "$VERSION" ]] && die "version specified more than once"
            VERSION="$1"
            ;;
    esac
    shift
done

[[ -n "$VERSION" ]] || { usage; exit 1; }

if ! [[ "$VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    die "version must look like X.Y.Z"
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

VERSION_FILE="include/options.h"
TAG="v${VERSION}"
TARBALL_URL="https://github.com/zrudnick/snowdrop/archive/refs/tags/${TAG}.tar.gz"
RECIPES_DIR="${BIOCONDA_RECIPES:-$SCRIPT_DIR/../bioconda-recipes}"
RECIPE="recipes/snowdrop/meta.yaml"
BRANCH="bump-snowdrop-${VERSION}"

# Subprojects the recipe downloads itself (htslib comes from Bioconda, the others
# from conda-forge)
VENDORED_WRAPS="quill unordered_dense"

[[ -f "$VERSION_FILE" ]] || die "not found: $VERSION_FILE"

# --- preconditions -----------------------------------------------------------

CURRENT_VERSION="$(sed -n 's/^#define VERSION "\(.*\)"/\1/p' "$VERSION_FILE")"
[[ -n "$CURRENT_VERSION" ]] || die "could not read the version from $VERSION_FILE"
[[ "$CURRENT_VERSION" == "$VERSION" ]] && die "snowdrop is already at version $VERSION"

git rev-parse "$TAG" >/dev/null 2>&1 && die "tag $TAG already exists"
[[ -z "$(git status --porcelain --untracked-files=no)" ]] || \
    die "snowdrop has uncommitted changes; commit or stash them first"
git remote get-url origin >/dev/null 2>&1 || die "git remote 'origin' is not configured"

# The bioconda checkout must be clean, have an upstream remote, and the recipe
# must already be in bioconda (the first version went in by hand)
if [[ "$BIOCONDA" == true ]]; then
    [[ -d "$RECIPES_DIR/.git" ]] || die "no bioconda-recipes checkout at $RECIPES_DIR (set BIOCONDA_RECIPES)"
    git -C "$RECIPES_DIR" remote get-url upstream >/dev/null 2>&1 || \
        die "$RECIPES_DIR has no 'upstream' remote (bioconda/bioconda-recipes)"
    [[ -z "$(git -C "$RECIPES_DIR" status --porcelain --untracked-files=no)" ]] || \
        die "$RECIPES_DIR has uncommitted changes; commit or stash them first"
    git -C "$RECIPES_DIR" rev-parse --verify --quiet "refs/heads/$BRANCH" >/dev/null && \
        die "branch $BRANCH already exists in $RECIPES_DIR"
    echo "Fetching bioconda upstream..."
    git -C "$RECIPES_DIR" fetch --quiet upstream
    git -C "$RECIPES_DIR" cat-file -e "upstream/master:$RECIPE" 2>/dev/null || \
        die "$RECIPE is not in bioconda yet (is the first snowdrop PR merged?)"

    # Each vendored wrap's source hash must be in the recipe; if a wrap changed,
    # the recipe's sources (and build.sh paths) need a hand update first
    UPSTREAM_RECIPE="$(git -C "$RECIPES_DIR" show "upstream/master:$RECIPE")"
    for w in $VENDORED_WRAPS; do
        hash="$(sed -n 's/^source_hash *= *//p' "subprojects/$w.wrap")"
        [[ -n "$hash" ]] || die "no source_hash in subprojects/$w.wrap"
        grep -q "$hash" <<<"$UPSTREAM_RECIPE" || \
            die "subprojects/$w.wrap changed (hash $hash is not in the recipe);
       update its url/sha256/folder in $RECIPE and the path in build.sh by hand"
    done
fi

echo "Current version : $CURRENT_VERSION"
echo "New version     : $VERSION"
echo "Tag             : $TAG"
if [[ "$BIOCONDA" == true ]]; then
    echo "Bioconda        : true ($RECIPES_DIR)"
else
    echo "Bioconda        : false"
fi
echo "Test            : $TEST"
echo "Dry-run         : $DRY_RUN"
echo

# If something fails before the commit, put the version file back
COMMIT_CREATED=false
cleanup() {
    local status=$?
    if [[ "$status" -ne 0 && "$DRY_RUN" == false && "$COMMIT_CREATED" == false ]]; then
        git checkout -- "$VERSION_FILE"
        echo "restored $VERSION_FILE after failure" >&2
    fi
    return "$status"
}
trap cleanup EXIT

# --- bump, build and check ---------------------------------------------------

echo "Bumping $VERSION_FILE: $CURRENT_VERSION -> $VERSION"
if [[ "$DRY_RUN" == true ]]; then
    echo "Dry-run: would rewrite #define VERSION and rebuild build/snowdrop"
else
    sed -i "s/^#define VERSION \".*\"/#define VERSION \"${VERSION}\"/" "$VERSION_FILE"
    [[ "$(sed -n 's/^#define VERSION "\(.*\)"/\1/p' "$VERSION_FILE")" == "$VERSION" ]] \
        || die "version bump failed"

    # Rebuild and make sure the binary reports the new version
    [[ -d build ]] || meson setup build --buildtype=release
    ninja -C build >/dev/null || die "build failed (run ninja -C build to see why)"
    [[ "$(build/snowdrop --version)" == "$VERSION" ]] || die "build/snowdrop --version does not report $VERSION"
    echo "build/snowdrop --version: $VERSION"
fi

if [[ "$TEST" == true ]]; then
    run tests/run_tests.sh quick
fi

# --- commit, tag and push ----------------------------------------------------

echo
run git add "$VERSION_FILE"
run git commit -m "release v${VERSION}"
[[ "$DRY_RUN" == false ]] && COMMIT_CREATED=true

run git tag -a "$TAG" -m "Release ${VERSION}"
run git push origin HEAD
run git push origin "$TAG"

# --- bioconda recipe ---------------------------------------------------------

if [[ "$BIOCONDA" == true ]]; then
    echo
    echo "Getting the sha256 of $TARBALL_URL"
    if [[ "$DRY_RUN" == true ]]; then
        SHA256="<sha256 of the $TAG tarball>"
    else
        # GitHub can take a moment to serve the tarball of a new tag
        SHA256=""
        for _ in $(seq 1 12); do
            if SHA256="$(curl -fsSL "$TARBALL_URL" | sha256sum | cut -d' ' -f1)" \
                && [[ -n "$SHA256" ]]; then
                break
            fi
            SHA256=""
            sleep 10
        done
        [[ "$SHA256" =~ ^[0-9a-f]{64}$ ]] || die "could not download $TARBALL_URL"
    fi
    echo "sha256: $SHA256"

    # New branch from bioconda's master; snowdrop's own sha256 is the first one
    # after the zrudnick/snowdrop url line
    run git -C "$RECIPES_DIR" switch -c "$BRANCH" upstream/master
    if [[ "$DRY_RUN" == true ]]; then
        echo "Dry-run: would set version $VERSION, snowdrop sha256 and build number 0 in $RECIPE"
    else
        f="$RECIPES_DIR/$RECIPE"
        sed -i "s/^{% set version = \".*\" %}/{% set version = \"${VERSION}\" %}/" "$f"
        sed -i "s/^  number: .*/  number: 0/" "$f"
        sed -i "s/sha256sum v[0-9.]*\.tar\.gz/sha256sum ${TAG}.tar.gz/" "$f"
        awk -v sha="$SHA256" '
            /zrudnick\/snowdrop\/archive/ { in_snowdrop = 1 }
            in_snowdrop && /^ *sha256:/ { sub(/sha256: .*/, "sha256: " sha); in_snowdrop = 0 }
            { print }' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
        grep -q "set version = \"${VERSION}\"" "$f" || die "recipe version update failed"
        grep -q "sha256: ${SHA256}" "$f" || die "recipe sha256 update failed"
        git -C "$RECIPES_DIR" --no-pager diff
    fi
    run git -C "$RECIPES_DIR" add "$RECIPE"
    run git -C "$RECIPES_DIR" commit -m "Update snowdrop to ${VERSION}"
    run git -C "$RECIPES_DIR" push -u origin "$BRANCH"

    # Link to open the PR from the fork (owner taken from the origin url)
    FORK_OWNER="$(git -C "$RECIPES_DIR" remote get-url origin | sed -E 's#.*github.com[:/]([^/]+)/.*#\1#')"
    echo
    echo "Open the pull request here, then comment '@BiocondaBot please add label' once CI passes:"
    echo "  https://github.com/bioconda/bioconda-recipes/compare/master...${FORK_OWNER}:bioconda-recipes:${BRANCH}?expand=1"
fi

echo
if [[ "$DRY_RUN" == true ]]; then
    echo "Dry-run complete"
else
    echo "Release complete for v${VERSION}"
fi
