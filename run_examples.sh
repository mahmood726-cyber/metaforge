#!/usr/bin/env bash
# Build all four example analyses and open them (Mac/Linux). Needs Python 3.
cd "$(dirname "$0")" || exit 1
for c in pairwise proportion nma doseresponse; do
  python3 run.py "configs/example_${c}.json" || { echo "Is Python 3 installed?"; exit 1; }
done
opener=""
command -v xdg-open >/dev/null 2>&1 && opener=xdg-open
command -v open >/dev/null 2>&1 && opener=open
if [ -n "$opener" ]; then
  for c in pairwise proportion nma doseresponse; do "$opener" "output/example_${c}.html"; done
else
  echo "Open the files in output/ in a browser."
fi
echo "To make your own: copy a file in configs/, edit it, then: python3 run.py configs/your_file.json"
