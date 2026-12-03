#!/usr/bin/env bash
# Serve dist/ on a free port and stop this run's preview when Cypress exits. Build first.
set -euo pipefail
cd "$(dirname "$0")/.."
port=$(node -e 'const s=require("net").createServer();s.listen(0,"127.0.0.1",()=>{console.log(s.address().port);s.close()})')
url="http://127.0.0.1:$port"
preview_log=$(mktemp)
# Own the preview process regardless of Astro's agent auto-backgrounding.
node_modules/.bin/astro preview --host 127.0.0.1 --port "$port" --ignore-lock >"$preview_log" 2>&1 &
preview_pid=$!
cleanup() {
  kill "$preview_pid" 2>/dev/null || true
  wait "$preview_pid" 2>/dev/null || true
  rm -f "$preview_log"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

for _ in $(seq 1 60); do
  kill -0 "$preview_pid" 2>/dev/null || break
  if curl --fail --silent --max-time 1 --output /dev/null "$url/"; then
    CYPRESS_BASE_URL="$url" node_modules/.bin/cypress run --e2e "$@"
    exit 0
  fi
  sleep 0.5
done

echo "The docs preview did not start at $url." >&2
cat "$preview_log" >&2
exit 1
