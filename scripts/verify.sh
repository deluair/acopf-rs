#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -d .github/workflows ]] && [[ -n "$(find .github/workflows \( -iname '*.yml' -o -iname '*.yaml' \) -print -quit)" ]]; then
    echo "Hosted workflows are prohibited" >&2
    exit 1
fi
if git rev-parse --git-dir >/dev/null 2>&1; then
    tracked=$(git ls-files)
    if grep -Ei '(^|/)(\.status|\.prompt\.txt|\.runner\.sh|\.run\.log|\.events\.jsonl|\.last\.md|[^/]*\.DONE|[^/]*\.(log|dta)|target/.*|__pycache__/.*|\.github/workflows/.*\.ya?ml)$' <<<"$tracked"; then
        echo "Unexpected tracked artifacts" >&2
        exit 1
    fi
fi
export RUSTFLAGS="-C target-cpu=native"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cargo fmt --all --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --release --locked
cargo build --release --locked --bins
export UV_CACHE_DIR="$PWD/target/uv-cache"
uv run --no-project --python 3.12 --with numpy==2.6.0 --with scipy==1.18.1 --with pypower==5.1.21 python benchmarks/check.py "$@"
