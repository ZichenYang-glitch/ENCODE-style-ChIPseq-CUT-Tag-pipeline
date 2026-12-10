#!/usr/bin/env bash
set -euo pipefail
export CGO_ENABLED=0 GOOS=linux GOARCH=amd64
go mod tidy
git diff --exit-code -- go.mod go.sum
test -z "$(git ls-files --others --exclude-standard -- go.sum)"
go mod verify
go mod edit -json | python3 -c 'import json, sys; sys.exit("Module replacements require review" if json.load(sys.stdin).get("Replace") else 0)'
if [[ -d vendor ]]; then
    go mod vendor
    git diff --exit-code -- vendor
    test -z "$(git ls-files --others --exclude-standard -- vendor)"
fi
binary="$RUNNER_TEMP/helixweave"
go build -trimpath -o "$binary" ./cmd/helixweave
readelf -lW "$binary" > "$RUNNER_TEMP/program-headers"
readelf -dW "$binary" > "$RUNNER_TEMP/dynamic-section"
if grep -Eq '^[[:space:]]*INTERP[[:space:]]' "$RUNNER_TEMP/program-headers" ||
    grep -Fq '(NEEDED)' "$RUNNER_TEMP/dynamic-section"; then
    echo "ELF contains PT_INTERP or DT_NEEDED" >&2
    exit 1
fi
go version -m "$binary" | tee "$RUNNER_TEMP/buildinfo.txt"
for pass in 1 2; do
    cyclonedx-gomod app -main cmd/helixweave -json -licenses -assert-licenses \
        -noserial -notimestamp -output "$RUNNER_TEMP/sbom-$pass.cdx.json"
done
cmp "$RUNNER_TEMP"/sbom-{1,2}.cdx.json
python3 scripts/ci/check_licenses.py --sbom "$RUNNER_TEMP/sbom-1.cdx.json" --buildinfo "$RUNNER_TEMP/buildinfo.txt"
