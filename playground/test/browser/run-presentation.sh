#!/usr/bin/env bash

set -Eeuo pipefail
IFS=$'\n\t'

[[ -n "${TMPDIR:-}" ]] || {
    echo "Set TMPDIR to the folder that holds the files of the run, the server's log, Chrome's profile and the PDFs" >&2
    exit 1
}
readonly SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
readonly PLAYGROUND_DIR="$(cd -- "${SCRIPT_DIR}/../.." && pwd)"
readonly SERVER_PORT="${LCM_PRESENTATION_TEST_PORT:-18094}"
readonly DEBUG_PORT="${LCM_PRESENTATION_DEBUG_PORT:-19334}"
readonly TEST_DIR="$(mktemp -d "${TMPDIR}/lcm-presentation.XXXXXXXX")"
server_pid=""
browser_pid=""

cleanup() {
    status=$?
    if [[ -n "${browser_pid}" ]]; then
        kill -- "-${browser_pid}" 2>/dev/null || true
        wait "${browser_pid}" 2>/dev/null || true
        # The other processes of the group end after this one, and write into the profile until then. The loop waits
        # for them, at most 5 s.
        for _ in {1..50}; do
            kill -0 -- "-${browser_pid}" 2>/dev/null || break
            sleep 0.1
        done
        # Chrome puts the socket of its profile in a folder of its own in TMPDIR, and leaves the folder when the
        # cleanup kills it. The profile links to that socket.
        socket="$(readlink -- "${TEST_DIR}/chrome/SingletonSocket" || true)"
        if [[ "${socket}" == */com.google.Chrome.*/SingletonSocket ]]; then
            rm -rf -- "${socket%/SingletonSocket}"
        fi
    fi
    if [[ -n "${server_pid}" ]]; then
        kill "${server_pid}" 2>/dev/null || true
        wait "${server_pid}" 2>/dev/null || true
    fi
    if [[ "${status}" -ne 0 && -f "${TEST_DIR}/server.log" ]]; then
        echo "Last lines of the server's log:" >&2
        tail -n 40 "${TEST_DIR}/server.log" >&2
    fi
    rm -rf -- "${TEST_DIR}"
}
trap cleanup EXIT HUP INT TERM

# The server renders the project, then serves it. Its log goes through a pipe, which passes each line on at once.
julia --startup-file=no --project="${PLAYGROUND_DIR}" -m Playground --port "${SERVER_PORT}" \
    > >(cat >"${TEST_DIR}/server.log") 2>&1 &
server_pid=$!

for _ in {1..1200}; do
    if curl -fsS "http://127.0.0.1:${SERVER_PORT}/presentations/specimen/" >/dev/null 2>&1; then
        break
    fi
    kill -0 "${server_pid}" 2>/dev/null || { echo "the server ended before it listened" >&2; exit 1; }
    sleep 0.5
done
curl -fsS "http://127.0.0.1:${SERVER_PORT}/presentations/specimen/" >/dev/null

browser="${LCM_BROWSER:-}"
if [[ -z "${browser}" ]]; then
    for candidate in google-chrome chromium chromium-browser google-chrome-stable; do
        if command -v "${candidate}" >/dev/null 2>&1; then
            browser="$(command -v "${candidate}")"
            break
        fi
    done
fi
[[ -n "${browser}" ]] || { echo "Chrome/Chromium not found" >&2; exit 1; }

# SwiftShader gives the headless browser the WebGL of the plots. Chrome and the processes it starts form a process
# group of their own, which the cleanup ends. Chrome downloads its components into TMPDIR in its first seconds. When
# the cleanup kills it then, the files stay. `--disable-background-networking` and `--disable-component-update` turn
# the downloads off.
setsid "${browser}" --headless=new --use-angle=swiftshader --enable-unsafe-swiftshader \
    --disable-background-networking --disable-component-update --no-first-run \
    --no-default-browser-check --remote-debugging-address=127.0.0.1 \
    --remote-debugging-port="${DEBUG_PORT}" \
    --user-data-dir="${TEST_DIR}/chrome" about:blank \
    >"${TEST_DIR}/chrome.log" 2>&1 &
browser_pid=$!

for _ in {1..120}; do
    if curl -fsS "http://127.0.0.1:${DEBUG_PORT}/json" >/dev/null 2>&1; then
        break
    fi
    sleep 0.1
done
curl -fsS "http://127.0.0.1:${DEBUG_PORT}/json" >/dev/null 2>&1

LCM_PRESENTATION_ARTIFACTS="${TEST_DIR}" node "${SCRIPT_DIR}/presentation_browser.mjs" \
    "http://127.0.0.1:${SERVER_PORT}" "http://127.0.0.1:${DEBUG_PORT}" "${server_pid}"

# Each PDF has one page per slide and, in place of each cell's frame, its placeholder: the cell's source with the
# numbers of its lines. The cells are the only code of the specimen. So a placeholder is a line numbered 1, and it
# begins with the first line of its cell. Each cell of cells.json has one, and there is no other.
for print_path in "${TEST_DIR}/direct-print.pdf" "${TEST_DIR}/preview-print.pdf"; do
    [[ "$(pdfinfo "${print_path}" | awk '/^Pages:/ {print $2}')" == "9" ]]
    pdftotext -layout "${print_path}" - | node -e '
        const fs = require("node:fs");
        const [cells, name] = [JSON.parse(fs.readFileSync(process.argv[1], "utf8")), process.argv[2]];
        const placeholders = fs.readFileSync(0, "utf8").split("\n").map(line => line.trimStart())
            .filter(line => /^1 {2,}\S/.test(line)).map(line => line.replace(/^1 +/, ""));
        const failures = cells.map(cell => cell.source.trim().split("\n")[0]).flatMap(first => {
            const count = placeholders.filter(line => line.startsWith(first)).length;
            return count === 1 ? [] : [`${name} holds the placeholder of the cell "${first}" ${count} times`];
        });
        if (placeholders.length !== cells.length) failures.push(
            `${name} holds ${placeholders.length} placeholders for the ${cells.length} cells of cells.json`);
        failures.forEach(failure => console.error(failure));
        process.exitCode = failures.length ? 1 : 0;
    ' "${PLAYGROUND_DIR}/_site/presentations/specimen/cells.json" "${print_path##*/}"
done

echo "The specimen passed its browser tests"
