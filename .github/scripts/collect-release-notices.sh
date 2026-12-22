#!/usr/bin/env bash
# Collect actual distribution documents from the locked target dependency graph.
# This is a material collection step, not a license-compatibility decision.
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 PACKAGE TARGET OUTPUT_DIRECTORY" >&2; exit 2; }
package=$1
target=$2
output=$3
fail() { printf 'Release notices: %s\n' "$*" >&2; exit 1; }
[[ ! -e "$output" && ! -L "$output" ]] || fail "output already exists: $output"
parent=$(cd -- "$(dirname -- "$output")" && pwd -P)
output="$parent/$(basename -- "$output")"
scratch=$(mktemp -d "$parent/.release-notices.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
mkdir "$scratch/documents"

# Cargo resolves the workspace feature union. A target-filtered normal-edge
# closure is a conservative superset of the binary's actual linked crates;
# dev/build-only and procedural-macro subgraphs do not enter this closure.
cargo metadata --locked --offline --format-version 1 --filter-platform "$target" > "$scratch/metadata.json"
jq -ce --arg package "$package" '
    . as $metadata |
    ($metadata.packages | map({key:.id,value:.}) | from_entries) as $packages |
    ($metadata.resolve.nodes | map({key:.id,value:[.deps[] |
        select(any(.dep_kinds[]; .kind == null)) | .pkg]}) | from_entries) as $edges |
    [$metadata.workspace_members[] | select($packages[.].name == $package)] as $roots |
    if ($roots | length) != 1 then error("expected one selected workspace package") else . end |
    def expand:
        . as $ids | ($ids + [$ids[] as $id |
            ($edges[$id] // error("missing resolved node: " + $id))[] |
            ($packages[.] // error("missing resolved package")) |
            select(all(.targets[].kind[]; . != "proc-macro")) | .id]) | unique;
    $roots | until(. == expand; expand) |
    map(select(. != $roots[0]) | $packages[.]) | sort_by(.name,.version,.id)
' "$scratch/metadata.json" > "$scratch/selected.json"

# Cargo on Windows returns native paths, even when called from Git Bash.
# Convert those only at the filesystem boundary; never expose source paths
# or Cargo's path-based package identities in the archive inventory.
shell_path() {
    case "$OSTYPE" in
        msys*|cygwin*) cygpath -u "$1" ;;
        *) printf '%s\n' "$1" ;;
    esac
}

copy_document() {
    local input=$1 relative=$2 destination=$3
    [[ -f "$input" && -r "$input" ]] || fail "unreadable distribution document: $input"
    mkdir -p -- "$(dirname -- "$destination/$relative")"
    cp -- "$input" "$destination/$relative"
}

# Include separate SPDX grants, notices and attribution documents rather than
# merely recording SPDX expressions or assuming a single LICENSE file. A
# declared license-file can be nested or inherited from a workspace root.
collect_package() {
    local item=$1 number=$2 name version source destination directory declared path entry relative base license_count=0
    name=$(jq -er .name <<<"$item")
    version=$(jq -er .version <<<"$item")
    [[ "$name" =~ ^[[:alnum:]_-]+$ && "$version" =~ ^[[:alnum:].+-]+$ ]] || fail "invalid package identity"
    printf -v directory '%04d-%s-%s' "$number" "$name" "$version"
    destination="$scratch/documents/$directory"
    mkdir "$destination"
    source=$(dirname -- "$(shell_path "$(jq -er .manifest_path <<<"$item")")")
    [[ -d "$source" ]] || fail "missing package source for $name $version"
    shopt -s nullglob nocasematch
    for entry in "$source"/*; do
        base=${entry##*/}
        case "$base" in
            license*|licence*|copying*|unlicense*|copyright*|notice*|authors*|third_party_license*|third-party-license*|third_party_notice*|third-party-notice*)
                if [[ -f "$entry" ]]; then
                    copy_document "$entry" "$base" "$destination"
                    case "$base" in
                        license*|licence*|copying*|unlicense*)
                            if [[ -s "$entry" ]]; then license_count=$((license_count + 1)); fi ;;
                    esac
                elif [[ -d "$entry" && ! -L "$entry" ]]; then
                    # Standard LICENSES and NOTICES directories may contain
                    # multiple files, including SPDX REUSE-style texts.
                    find "$entry" -type f -print0 > "$scratch/paths"
                    while IFS= read -r -d '' path; do
                        relative=${path#"$source/"}
                        copy_document "$path" "$relative" "$destination"
                        case "$base" in
                            license*|licence*|copying*|unlicense*)
                                if [[ -s "$path" ]]; then license_count=$((license_count + 1)); fi ;;
                        esac
                    done < "$scratch/paths"
                fi ;;
        esac
    done
    declared=$(jq -r '.license_file // empty' <<<"$item")
    relative=
    if [[ -n "$declared" ]]; then
        path=$(shell_path "$declared")
        [[ "$path" == /* ]] || path="$source/$path"
        [[ -s "$path" ]] || fail "missing declared license-file for $name $version"
        # Do not let an inherited ../ path escape the package's output.
        # Preserve its basename under an explicit, collision-free directory.
        relative="declared-license/${path##*/}"
        copy_document "$path" "$relative" "$destination"
        license_count=$((license_count + 1))
    fi
    ((license_count > 0)) || fail "no nonempty license text found for $name $version; review the package"
    jq -c --arg directory "$directory" --arg declared "$relative" '
        {name,version,license,source_kind:(if .source == null then "local" else (.source | split("+")[0]) end),
         directory:$directory,declared_license:(if $declared == "" then null else $declared end)}
    ' <<<"$item" >> "$scratch/inventory.jsonl"
}

: > "$scratch/inventory.jsonl"
number=0
while IFS= read -r item; do
    number=$((number + 1))
    collect_package "$item" "$number"
done < <(jq -c '.[]' "$scratch/selected.json")
jq -s --arg target "$target" --arg package "$package" '{package:$package,target:$target,dependencies:.}' \
    "$scratch/inventory.jsonl" > "$scratch/documents/index.json"
mv -- "$scratch/documents" "$output"
