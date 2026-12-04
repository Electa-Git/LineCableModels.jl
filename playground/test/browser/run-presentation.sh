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
    if [[ "${status}" -ne 0 && -f "${TEST_DIR}/chrome.log" ]]; then
        echo "Last lines of Chrome's log:" >&2
        tail -n 40 "${TEST_DIR}/chrome.log" >&2
    fi
    rm -rf -- "${TEST_DIR}"
}
trap cleanup EXIT HUP INT TERM

# The server renders the project, then serves it. Its log goes through a pipe, which passes each line on at once.
julia --startup-file=no --project="${PLAYGROUND_DIR}" -m Playground --port "${SERVER_PORT}" \
    "${PLAYGROUND_DIR}/presentations" "${PLAYGROUND_DIR}/test/fixtures" \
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

# Chrome prints three PDFs of the specimen, one page per slide. The first comes from the preview that the deck opens,
# and the second from the deck that E returns to. In both, the page of "Balanced evidence" holds the source of the echo
# cell and its value once each. The page of "Persistent live viewport" holds an image of at least 600 px in width and
# the label of the slider.
#
# For the third PDF, a tab without stored answers opens the preview by its address. There the echo cell has its source
# alone. The line of the page stands once for each frame of a cell that hides its source. In every PDF, the first line
# of the source of an echo cell stands once. No line of a cell that hides its source stands anywhere, between spaces or
# the ends of a line.
for print_path in "${TEST_DIR}/preview-print.pdf" "${TEST_DIR}/direct-print.pdf" "${TEST_DIR}/address-print.pdf"; do
    [[ "$(pdfinfo "${print_path}" | awk '/^Pages:/ {print $2}')" == "10" ]]
    node -e '
        const fs = require("node:fs");
        const { execFileSync } = require("node:child_process");
        const [cells, page, path] = [JSON.parse(fs.readFileSync(process.argv[1], "utf8")),
            fs.readFileSync(process.argv[2], "utf8"), process.argv[3]];
        const name = path.split("/").pop();
        const pages = execFileSync("pdftotext", ["-layout", path, "-"], { encoding: "utf8" }).split("\f");
        const lines = pages.join("\n").split("\n");
        const count = (fragment, text = lines) => text.reduce((sum, line) => sum + line.split(fragment).length - 1, 0);
        const slide = title => pages.findIndex(text => text.split("\n").some(line => line.trim() === title));
        // pdfimages lists one image per row: its page, number, type and width, among other columns.
        const images = execFileSync("pdfimages", ["-list", path], { encoding: "utf8" }).split("\n").slice(2)
            .map(row => row.trim().split(/\s+/)).filter(row => row[2] === "image")
            .map(row => ({ page: Number(row[0]) - 1, width: Number(row[3]) }));
        const frames = [...page.matchAll(
            /data-lcm-src="live\/cells\/(\d+)"[^>]*><\/iframe><figcaption class="lcm-live-placeholder">\s*(?:<p>([^<]*)<\/p>)?/g)]
            .map(([, index, quiet]) => ({ cell: cells[Number(index) - 1], quiet }));
        const failures = frames.filter(frame => frame.cell.echo).flatMap(({ cell }) => {
            const first = cell.source.trim().split("\n")[0];
            const found = count(first);
            return found === 1 ? [] : [`${name} holds the source of the cell "${first}" ${found} times`];
        });
        const hidden = frames.filter(frame => !frame.cell.echo);
        hidden.filter(frame => frame.quiet === undefined).forEach(({ cell }) => failures.push(
            `the page gives cell ${cell.index}, which hides its source, no line in place of its frame`));
        for (const cell of cells.filter(cell => !cell.echo)) {
            for (const line of cell.source.split("\n").map(line => line.trim()).filter(line => line)) {
                if (lines.some(text => ` ${text} `.includes(` ${line} `))) {
                    failures.push(`${name} holds the line "${line}" of cell ${cell.index}, which hides its source`);
                }
            }
        }
        const balanced = pages[slide("Balanced evidence")]?.split("\n") ?? [];
        const value = count("(R = 0.05, L =", balanced);
        if (name === "address-print.pdf") {
            if (value !== 0) failures.push(`${name} holds the value of the echo cell ${value} times`);
            const quiet = hidden.map(frame => frame.quiet).filter(line => line !== undefined);
            for (const line of new Set(quiet)) {
                const [found, expected] = [count(line), quiet.filter(other => other === line).length];
                if (found !== expected) failures.push(`${name} holds the line "${line}" ${found} times, for ${expected} frames`);
            }
        } else {
            for (const [fragment, found] of [["ω = 2π * 50", count("ω = 2π * 50", balanced)], ["(R = 0.05, L =", value]]) {
                if (found !== 1) failures.push(`the page of "Balanced evidence" in ${name} holds "${fragment}" ${found} times`);
            }
            const plot = slide("Persistent live viewport");
            const widths = images.filter(image => image.page === plot).map(image => image.width);
            if (!widths.some(width => width >= 600)) {
                failures.push(`the page of "Persistent live viewport" in ${name} holds images ${widths.length ?
                    "of " + widths.join(", ") + " px in width" : "none"}, and none of at least 600 px`);
            }
            if (!pages[plot]?.includes("Earth resistivity")) {
                failures.push(`the page of "Persistent live viewport" in ${name} lacks "Earth resistivity"`);
            }
        }
        for (const fragment of ["Bonito.Slider", "WGLMakie.activate!"]) {
            if (count(fragment)) failures.push(`${name} holds "${fragment}"`);
        }
        // The last line of each page holds the number of its slide alone.
        pages.slice(0, -1).forEach((text, index) => {
            const last = text.split("\n").filter(line => line.trim()).pop()?.trim();
            if (last !== String(index + 1)) failures.push(`page ${index + 1} of ${name} ends with "${last}"`);
        });
        failures.forEach(failure => console.error(failure));
        process.exitCode = failures.length ? 1 : 0;
    ' "${PLAYGROUND_DIR}/_site/presentations/specimen/cells.json" \
        "${PLAYGROUND_DIR}/_site/presentations/specimen/index.html" "${print_path}"
done

echo "The specimen passed its browser tests"
