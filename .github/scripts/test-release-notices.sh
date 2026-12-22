#!/usr/bin/env bash
# Independent local dependency graph: no network or compiled fixtures.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/../.." && pwd -P)
collector="$root/.github/scripts/collect-release-notices.sh"
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch"
cp "$root/rust-toolchain.toml" rust-toolchain.toml
# The fixture is entirely local and does not compile. Avoid acquiring the
# real registry cache lock for its synthetic metadata-only workspace.
export CARGO_HOME="$scratch/cargo-home"
mkdir -p "$CARGO_HOME"
cat > Cargo.toml <<'TOML'
[workspace]
resolver = "3"
members = ["app", "ordinary", "transitive", "development", "buildonly", "derive", "derivechild", "linuxonly", "windowsonly", "unused"]
TOML
for name in app ordinary transitive development buildonly derive derivechild linuxonly windowsonly unused; do
    mkdir -p "$name/src"
    printf '[package]\nname = "%s"\nversion = "0.1.0"\nedition = "2024"\nlicense = "MIT"\n' "$name" > "$name/Cargo.toml"
    printf 'Independent license witness: %s\n' "$name" > "$name/LICENSE"
    : > "$name/src/lib.rs"
done
cat >> app/Cargo.toml <<'TOML'
[dependencies]
ordinary = { path = "../ordinary" }
derive = { path = "../derive" }
[dev-dependencies]
development = { path = "../development" }
[build-dependencies]
buildonly = { path = "../buildonly" }
[target.'cfg(target_os = "linux")'.dependencies]
linuxonly = { path = "../linuxonly" }
[target.'cfg(target_os = "windows")'.dependencies]
windowsonly = { path = "../windowsonly" }
TOML
cat >> ordinary/Cargo.toml <<'TOML'
[dependencies]
transitive = { path = "../transitive" }
TOML
cat >> derive/Cargo.toml <<'TOML'
[lib]
proc-macro = true
[dependencies]
derivechild = { path = "../derivechild" }
TOML
# The declared text is deliberately outside the package root. Its original
# path is not a suitable archive path. Additional texts must also survive.
cat > transitive/Cargo.toml <<'TOML'
[package]
name = "transitive"
version = "0.1.0"
edition = "2024"
license-file = "../shared-terms.txt"
TOML
printf 'Custom inherited distribution terms\n' > shared-terms.txt
rm transitive/LICENSE
mkdir -p transitive/LICENSES/nested
printf 'Separate grant\n' > transitive/LICENSES/nested/grant.txt
printf 'Attribution\n' > transitive/NOTICE
printf 'Not a distribution document\n' > transitive/README.md
mkdir -p transitive/third_party_sources
printf 'Unrelated source\n' > transitive/third_party_sources/code.txt
cargo generate-lockfile --offline
for target in x86_64-unknown-linux-musl x86_64-pc-windows-msvc; do
    result="$scratch/$target"
    bash "$collector" app "$target" "$result"
    if [[ "$target" == *windows* ]]; then platform=windowsonly; else platform=linuxonly; fi
    jq -e --arg platform "$platform" --arg target "$target" '
        .package == "app" and .target == $target and
        ([.dependencies[].name] | sort) == (["ordinary","transitive",$platform] | sort)
    ' "$result/index.json" >/dev/null
    directory=$(jq -er '.dependencies[] | select(.name == "transitive") | .directory' "$result/index.json")
    declared=$(jq -er '.dependencies[] | select(.name == "transitive") | .declared_license' "$result/index.json")
    cmp shared-terms.txt "$result/$directory/$declared"
    cmp transitive/LICENSES/nested/grant.txt "$result/$directory/LICENSES/nested/grant.txt"
    cmp transitive/NOTICE "$result/$directory/NOTICE"
    [[ ! -e "$result/$directory/README.md" && ! -e "$result/$directory/third_party_sources" ]]
    for name in ordinary "$platform"; do
        directory=$(jq -er --arg name "$name" '.dependencies[]|select(.name==$name)|.directory' "$result/index.json")
        cmp "$name/LICENSE" "$result/$directory/LICENSE"
    done
    if [[ $(cat "$result/index.json") == *"$scratch"* ]]; then
        echo "absolute workspace path escaped into release inventory" >&2
        exit 1
    fi
    bash "$collector" app "$target" "$result-repeat"
    diff -r "$result" "$result-repeat"
done
rm shared-terms.txt
if bash "$collector" app x86_64-unknown-linux-musl "$scratch/rejected-declared" >/dev/null 2>&1; then
    echo "Missing declared license-file accepted" >&2
    exit 1
fi
[[ ! -e "$scratch/rejected-declared" ]]
printf 'Custom inherited distribution terms\n' > shared-terms.txt
rm ordinary/LICENSE
if bash "$collector" app x86_64-unknown-linux-musl "$scratch/rejected-text" >/dev/null 2>&1; then
    echo "Missing ordinary license text accepted" >&2
    exit 1
fi
[[ ! -e "$scratch/rejected-text" ]]
printf 'Release notice graph, target, attribution, deterministic output and missing-text checks passed\n'
