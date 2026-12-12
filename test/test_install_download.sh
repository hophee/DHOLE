#!/usr/bin/env bash
set -euo pipefail

SOURCE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source <(sed -n '/^download_gzip_if_missing() ($/,/^)/p' "$SOURCE_DIR/install.sh")
work="$(mktemp -d "${TMPDIR:-/tmp}/download test.XXXXXX")"
trap 'rm -rf -- "$work"' EXIT
destination="$work/example file"
printf 'complete\n' | gzip -c > "$work/fixture.gz"

# No network. Record each request outside the function's subshell.
curl() {
  echo request >> "$work/requests"
  [[ "${!#}" == "$work"/.download.*/archive.gz ]] || return 1
  cp "$work/fixture.gz" "${!#}"
}
fetch() { download_gzip_if_missing mock "$destination"; }
gzip() {
  if [[ "${interrupt:-0}" == 1 ]]; then
    printf 'partial'
    return 130
  fi
  command gzip "$@"
}

if interrupt=1 fetch; then exit 1; fi
[[ ! -e "$destination" && ! -e "$destination.sha256" ]]
if compgen -G "$work/.download.*" > /dev/null; then exit 1; fi
printf 'old truncated' > "$destination"
if interrupt=1 fetch; then exit 1; fi
[[ "$(cat "$destination")" == 'old truncated' ]]
fetch
[[ "$(cat "$destination")" == complete && "$(cat "$destination.~1~")" == 'old truncated' ]]
fetch
[[ "$(wc -l < "$work/requests")" -eq 3 ]]
printf 'changed' > "$destination"
fetch
[[ "$(cat "$destination")" == complete && "$(cat "$destination.~2~")" == changed ]]
mkdir "$work/existing directory"
if download_gzip_if_missing mock "$work/existing directory" 2> "$work/error"; then exit 1; fi
[[ -d "$work/existing directory" ]]
printf 'corrupt' > "$work/fixture.gz"
printf 'changed again' > "$destination"
if fetch 2> "$work/error"; then exit 1; fi
[[ "$(cat "$destination")" == 'changed again' && -s "$work/error" ]]
printf 'TEST PASSED: interrupted downloads, corrupt archives and cache validation.\n'
