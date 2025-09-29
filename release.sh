#!/usr/bin/env bash
# Usage: ./release.sh v0.1.0
set -euo pipefail

TAG="${1:-v0.1.0}"
TITLE="Neisseria gonorrhoeae Workflow Comparator ${TAG}"

# Check CLI deps
command -v git >/dev/null || { echo "git not found"; exit 1; }
command -v gh  >/dev/null || { echo "gh (GitHub CLI) not found: https://cli.github.com/"; exit 1; }

# Ensure we're in a git repo and on a clean branch
git rev-parse --git-dir >/dev/null
if ! git diff --quiet || ! git diff --cached --quiet; then
  echo "Working tree not clean. Commit or stash changes first."; exit 1
fi

# Make sure notes exist
[ -f RELEASE_NOTES.md ] || { echo "RELEASE_NOTES.md missing"; exit 1; }

# Create annotated tag and push it
git tag -a "${TAG}" -m "${TITLE}"
git push origin "${TAG}"

# Prepare assets to attach if present
ASSETS=()
[ -f README_EN.pdf ] && ASSETS+=("README_EN.pdf")
[ -f README_TH.pdf ] && ASSETS+=("README_TH.pdf")
[ -f requirements.txt ] && ASSETS+=("requirements.txt")

# Create (or update) the GitHub Release
gh release create "${TAG}" "${ASSETS[@]}" \
  --title "${TITLE}" \
  --notes-file RELEASE_NOTES.md \
  --latest
