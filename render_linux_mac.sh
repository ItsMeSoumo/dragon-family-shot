#!/usr/bin/env bash
# ./render_linux_mac.sh [samples] [percent]     quick test: ./render_linux_mac.sh 32 50
set -euo pipefail; cd "$(dirname "$0")"; S=${1:-256}; P=${2:-100}; B=${BLENDER:-blender}
[ -z "${BLENDER:-}" ] && [ -x /Applications/Blender.app/Contents/MacOS/Blender ] && B=/Applications/Blender.app/Contents/MacOS/Blender
"$B" --version | head -1 || { echo "Blender 5.2 not found. Use: BLENDER=/path/to/blender $0"; exit 1; }
[ -f scene.blend ] || "$B" -b --factory-startup --python-exit-code 1 -P src/shot.py -- build
"$B" -b scene.blend --python-exit-code 1 -P src/render.py -- --out "frames_$P" --samples "$S" --percent "$P"
command -v ffmpeg >/dev/null || { echo "Frames are ready in frames_$P. Install ffmpeg to make the mp4."; exit 0; }
"$B" -b --factory-startup --python-exit-code 1 -P src/make_video.py -- "frames_$P" "dragon_shot_$P.mp4"
