#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

BIN_PATH="${1:-${REPO_ROOT}/target/release/primerMAN}"
OUT_DMG="${2:-${REPO_ROOT}/dist/primerMAN-0.4.6-macos-universal.dmg}"
CLI_BIN_PATH="${3:-}"

if [[ ! -f "${BIN_PATH}" ]]; then
    echo "Error: binary not found at ${BIN_PATH}" >&2
    exit 1
fi

STAGE_DIR="${SCRIPT_DIR}/staging"
APP_DIR="${STAGE_DIR}/primerMAN.app"

rm -rf "${STAGE_DIR}"
mkdir -p "${APP_DIR}/Contents/MacOS"
mkdir -p "${APP_DIR}/Contents/Resources"
mkdir -p "$(dirname "${OUT_DMG}")"

cp "${BIN_PATH}" "${APP_DIR}/Contents/MacOS/primerMAN"
chmod +x "${APP_DIR}/Contents/MacOS/primerMAN"
if [[ -n "${CLI_BIN_PATH}" && -f "${CLI_BIN_PATH}" ]]; then
    cp "${CLI_BIN_PATH}" "${APP_DIR}/Contents/MacOS/primerman-cli"
    chmod +x "${APP_DIR}/Contents/MacOS/primerman-cli"
fi
cp "${SCRIPT_DIR}/Info.plist" "${APP_DIR}/Contents/Info.plist"
if [[ -f "${REPO_ROOT}/assets/icon.icns" ]]; then
    cp "${REPO_ROOT}/assets/icon.icns" "${APP_DIR}/Contents/Resources/primerMAN.icns"
fi

for doc in LICENSE THIRD_PARTY_NOTICES.md THIRD_PARTY_LICENSES.txt README.md config.json.example; do
    if [[ -f "${REPO_ROOT}/${doc}" ]]; then
        cp "${REPO_ROOT}/${doc}" "${APP_DIR}/Contents/Resources/${doc}"
    fi
done
if [[ -f "${REPO_ROOT}/docs/AI_CLI_GUIDE.md" ]]; then
    mkdir -p "${APP_DIR}/Contents/Resources/docs"
    cp "${REPO_ROOT}/docs/AI_CLI_GUIDE.md" "${APP_DIR}/Contents/Resources/docs/AI_CLI_GUIDE.md"
fi

if [[ -d "${REPO_ROOT}/data" ]]; then
    mkdir -p "${APP_DIR}/Contents/Resources/data"
    for data_file in genome.fa.gz ann.gff3.gz README.md; do
        if [[ -f "${REPO_ROOT}/data/${data_file}" ]]; then
            cp "${REPO_ROOT}/data/${data_file}" "${APP_DIR}/Contents/Resources/data/${data_file}"
        fi
    done
fi

# Ad-hoc sign so Gatekeeper allows local launch (with right-click -> Open)
codesign --force --deep --sign - "${APP_DIR}"

ln -s /Applications "${STAGE_DIR}/Applications"

rm -f "${OUT_DMG}"
hdiutil create \
    -volname "primerMAN" \
    -srcfolder "${STAGE_DIR}" \
    -ov \
    -format UDZO \
    "${OUT_DMG}"

rm -rf "${STAGE_DIR}"
echo "Built macOS installer: ${OUT_DMG}"
ls -lh "${OUT_DMG}"
