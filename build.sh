#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ ! -d basalt ]]; then
  git clone --no-checkout https://github.com/VladyslavUsenko/basalt.git basalt
  git -C basalt checkout --detach 0f3b2b52c807f70ff4e2973ce253c73329eea7bc
  git -C basalt submodule update --init --recursive
  git -C basalt apply ../patches/basalt.patch
  cp patches/fix-gcc11-curly-quotes.patch basalt/vcpkg/ports/realsense2/
fi
if [[ ! -x basalt/build/relwithdebinfo/basalt_vio ]]; then
  (cd basalt && cmake --preset relwithdebinfo -DBASALT_BUILD_SHARED_LIB=ON && cmake --build --preset relwithdebinfo --target basalt_vio -j2)
fi
python3 nori_tools/build_geometry_guided_vio.py
python3 nori_tools/build_fresh_stereo_vio.py --output tools/fresh_stereo_vio_v3
python3 nori_tools/build_live_stereo_vio.py --output tools/live_stereo_vio_v2
