#!/usr/bin/env bash
# Exercise every release layout and the version guard without uploading.
set -euo pipefail
# This metadata-only fixture spans every release architecture. The campaign
# inherits host-native codegen flags, which cannot describe foreign targets.
# Keep target-specific Cargo configuration and the managed compiler wrapper.
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS CARGO_BUILD_RUSTFLAGS
root=$(cd -- "$(dirname -- "$0")/../.." && pwd -P)
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
version=$(bash "$root/.github/scripts/release-version.sh" "")
tag="v$version"
bash "$root/.github/scripts/test-release-notices.sh"
# Resolve all target sources once; subsequent archive collectors are offline.
(cd "$root" && cargo metadata --locked --format-version 1) > "$scratch/metadata.json"
metadata=$(jq -ce '.packages[] | select(.name == "ngspice-rs") | .metadata.binstall' "$scratch/metadata.json")
[[ $(bash "$root/.github/scripts/release-version.sh" "$tag") == "$version" ]]
if bash "$root/.github/scripts/release-version.sh" "v0.0.0-invalid" >/dev/null 2>&1; then
    echo "Mismatched release tag was accepted" >&2
    exit 1
fi
for target in x86_64-unknown-linux-musl aarch64-unknown-linux-musl x86_64-apple-darwin aarch64-apple-darwin x86_64-pc-windows-msvc; do
    binary=spice-rs
    extension=tar.gz
    if [[ "$target" == *windows* ]]; then
        binary=spice-rs.exe
        extension=zip
    fi
    mkdir -p "$scratch/target/$target/release" "$scratch/unpacked/$target"
    printf 'fixture for %s\n' "$target" > "$scratch/target/$target/release/$binary"
    archive=$(bash "$root/.github/scripts/package-release.sh" "$target" "$tag" "$scratch/target" "$scratch/dist")
    name="ngspice-rs-$target-$tag"
    [[ "$archive" == "$scratch/dist/$name.$extension" ]]
    # Validate the actual binstall metadata, not only the packaging template.
    # GNU hosts use the corresponding static musl release.
    hosts=("$target")
    case "$target" in
        *-unknown-linux-musl) hosts+=("${target%-musl}-gnu") ;;
    esac
    for host in "${hosts[@]}"; do
        jq -e --arg host "$host" --arg version "$version" --arg file "${archive##*/}" \
            --arg binary "$name/$binary" '
            def expand:
                gsub("\\{ name \\}"; "ngspice-rs") |
                gsub("\\{ target \\}"; $host) |
                gsub("\\{ version \\}"; $version) |
                gsub("\\{ bin \\}"; "spice-rs") |
                gsub("\\{ binary-ext \\}"; if $host | contains("windows") then ".exe" else "" end);
            . as $base | ($base + ($base.overrides[$host] // {})) |
            (.["pkg-url"] | expand | split("/") | last) == $file and
            (.["bin-dir"] | expand) == $binary and
            .["pkg-fmt"] == (if $host | contains("windows") then "zip" else "tgz" end)
        ' <<< "$metadata" >/dev/null
    done
    unpacked="$scratch/unpacked/$target"
    if [[ "$extension" == zip ]]; then
        7z x "-o$unpacked" "$archive" >/dev/null
    else
        tar -xzf "$archive" -C "$unpacked"
    fi
    cmp "$scratch/target/$target/release/$binary" "$unpacked/$name/$binary"
    for file in README.md COPYING NOTICE AUTHORS LICENSE-ECL-2.0; do
        cmp "$root/$file" "$unpacked/$name/$file"
    done
    notices="$unpacked/$name/dependency-notices"
    jq -e --arg target "$target" '
        .package == "ngspice-rs" and .target == $target and
        (.dependencies | length > 0) and
        ([.dependencies[].directory] | length == (unique | length))
    ' "$notices/index.json" >/dev/null
    # Independently enumerate the binary's normal non-proc-macro tree;
    # Cargo metadata may conservatively include extra workspace features.
    (cd "$root" && cargo tree --locked --offline -p ngspice-rs --target "$target" \
        --edges normal,no-proc-macro --prefix none --format '{p}' --color never) > "$scratch/tree"
    while read -r dependency dependency_version _; do
        [[ "$dependency" != ngspice-rs ]] || continue
        jq -e --arg name "$dependency" --arg version "${dependency_version#v}" '
            any(.dependencies[]; .name == $name and .version == $version)
        ' "$notices/index.json" >/dev/null
    done < "$scratch/tree"
    # The archived intrinsic and EKV notices are the actual motivating
    # regression: compare against their exact locked package sources.
    for dependency in model-compact-intrinsic model-kernel-ekv; do
        directory=$(jq -er --arg name "$dependency" '.dependencies[]|select(.name==$name)|.directory' "$notices/index.json")
        source=$(jq -er --arg name "$dependency" '.packages[]|select(.name==$name)|.manifest_path' "$scratch/metadata.json")
        source=$(dirname -- "$source")
        cmp "$source/LICENSE" "$notices/$directory/LICENSE"
        if [[ "$dependency" == model-kernel-ekv ]]; then
            cmp "$source/NOTICE" "$notices/$directory/NOTICE"
            cmp "$source/LICENSE-ECL-2.0" "$notices/$directory/LICENSE-ECL-2.0"
        fi
    done
    [[ $(find "$unpacked/$name" -maxdepth 1 -type f | wc -l) -eq 6 ]]
done
if bash "$root/.github/scripts/package-release.sh" x86_64-unknown-linux-musl "$tag" "$scratch/target" "$scratch/dist" >/dev/null 2>&1; then
    echo "Existing release archive was overwritten" >&2
    exit 1
fi
if bash "$root/.github/scripts/package-release.sh" unsupported "$tag" "$scratch/target" "$scratch/dist" >/dev/null 2>&1; then
    echo "Unsupported release target was accepted" >&2
    exit 1
fi
printf 'All five release archive layouts and negative guards passed\n'
