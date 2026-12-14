# syntax=docker/dockerfile:1

FROM rust:1.83-bookworm AS builder

SHELL ["/bin/bash", "-euo", "pipefail", "-c"]

RUN apt-get update && apt-get install -y --no-install-recommends \
        zlib1g-dev \
        libdeflate-dev \
        libsqlite3-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY . /src

ARG INCLUDE_EXPERIMENTAL=0
ARG CARGO_BUILD_JOBS=4

RUN <<'EOF'
set -euo pipefail
mkdir -p /opt/danaseq-rust/bin

mapfile -t manifests < <(find /src -maxdepth 3 -name Cargo.toml | sort)
if [ "${#manifests[@]}" -ne 72 ]; then
    echo "ERROR: Expected 72 Cargo.toml manifests, found ${#manifests[@]}" >&2
    exit 1
fi

expected_bins=()
for manifest in "${manifests[@]}"; do
    crate_dir="$(dirname "$manifest")"
    crate_rel="${crate_dir#/src/}"
    if [ "$INCLUDE_EXPERIMENTAL" != "1" ] && \
       { [ "$crate_rel" = "dbg-asm-rs" ] || [ "$crate_rel" = "lr-asm-rs" ] || [ "$crate_rel" = "myloasm-rs" ]; }; then
        echo "Skipping experimental prototype: $crate_rel"
        continue
    fi
    bin_name="$(basename "$crate_dir")"
    echo "Building $crate_rel ($bin_name)..."
    cargo build --release -j "$CARGO_BUILD_JOBS" --manifest-path "$manifest" || exit 1
    built_bin="$crate_dir/target/release/$bin_name"
    if [ ! -x "$built_bin" ]; then
        echo "ERROR: Expected release binary missing or not executable: $built_bin" >&2
        exit 1
    fi
    install -m 0755 "$built_bin" "/opt/danaseq-rust/bin/$bin_name" || exit 1
    strip "/opt/danaseq-rust/bin/$bin_name" || exit 1
    expected_bins+=("$bin_name")
    rm -rf "$crate_dir/target"
done

expected_count=69
if [ "$INCLUDE_EXPERIMENTAL" = "1" ]; then
    expected_count=72
fi
if [ "${#expected_bins[@]}" -ne "$expected_count" ]; then
    echo "ERROR: Built ${#expected_bins[@]} binaries, expected $expected_count" >&2
    exit 1
fi

for bin_name in "${expected_bins[@]}"; do
    if [ ! -x "/opt/danaseq-rust/bin/$bin_name" ]; then
        echo "ERROR: Missing final executable /opt/danaseq-rust/bin/$bin_name" >&2
        exit 1
    fi
done
echo "Verified all ${#expected_bins[@]} executables in /opt/danaseq-rust/bin"
EOF

FROM debian:bookworm-slim AS runtime

SHELL ["/bin/bash", "-euo", "pipefail", "-c"]

RUN apt-get update && apt-get install -y --no-install-recommends \
        zlib1g \
        libdeflate0 \
        libsqlite3-0 \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /opt/danaseq-rust/bin /opt/danaseq-rust/bin
COPY LICENSE /usr/share/doc/danaseq-rust/LICENSE
COPY comebin-rs/LICENSE /usr/share/doc/danaseq-rust/LICENSE-comebin-rs
COPY metabat-rs/LICENSE /usr/share/doc/danaseq-rust/LICENSE-metabat-rs
COPY semibin-rs/LICENSE /usr/share/doc/danaseq-rust/LICENSE-semibin-rs
COPY orfcall-rs/LICENSE /usr/share/doc/danaseq-rust/LICENSE-orfcall-rs-GPL-3.0
COPY bbtools-rs/bbduk-rs/resources/LICENSE.bbmap /usr/share/doc/danaseq-rust/LICENSE.bbmap
COPY README.md /usr/share/doc/danaseq-rust/README.md
COPY CRATES.md /usr/share/doc/danaseq-rust/CRATES.md

ENV PATH="/opt/danaseq-rust/bin:${PATH}" \
    DANASEQ_BIN_DIR="/opt/danaseq-rust/bin"

WORKDIR /work
ENTRYPOINT []
CMD ["danaseq-rs", "--help"]
