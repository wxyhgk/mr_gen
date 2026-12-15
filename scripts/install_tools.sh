#!/bin/bash
# 装 xtb 6.7.1 和 sTDA-xTB（都来自 grimme-lab 官方 GitHub 发布），装到 $1（默认 ~/tools），写出 env.sh
set -e
T=${1:-$HOME/tools}; mkdir -p $T/bin && cd $T
curl -sSL -o xtb.tar.xz https://github.com/grimme-lab/xtb/releases/download/v6.7.1/xtb-6.7.1-linux-x86_64.tar.xz
tar xf xtb.tar.xz && rm xtb.tar.xz && ln -sf $T/xtb-dist/bin/xtb $T/bin/xtb
curl -sSL -o bin/stda https://github.com/grimme-lab/stda/releases/download/v1.6.3/stda_v1.6.3
curl -sSL -o bin/xtb4stda https://github.com/grimme-lab/stda/releases/download/v1.6.3/xtb4stda
chmod +x bin/*
for f in .param_stda1.xtb .param_stda2.xtb; do curl -sSL -o $f https://raw.githubusercontent.com/grimme-lab/xtb4stda/master/$f; done
cat > $T/env.sh <<EOF
export PATH=$T/bin:\$PATH
export XTBPATH=$T/xtb-dist/share/xtb
export XTB4STDAHOME=$T
EOF
echo "done. source $T/env.sh"
