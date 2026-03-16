#!/bin/bash
# setup_repo.sh — run once after cloning to create directory structure
# Usage: bash setup_repo.sh

set -e

echo "Creating esophageal-crest repo structure..."

# Directories
mkdir -p data/raw/GSE138669
mkdir -p data/processed
mkdir -p results/tables
mkdir -p figures
mkdir -p logs

# .gitkeep files (so empty dirs are tracked by git)
touch data/raw/GSE138669/.gitkeep
touch data/processed/.gitkeep
touch results/tables/.gitkeep
touch figures/.gitkeep
touch logs/.gitkeep

echo "Done. Directory structure:"
find . -not -path './.git/*' -not -name '*.py' -not -name '*.ipynb' \
       -not -name '*.md' -not -name '*.sh' -not -name '*.yml' \
  | sort

echo ""
echo "Next steps:"
echo "  1. git add ."
echo "  2. git commit -m 'Initial repo structure'"
echo "  3. git push"
