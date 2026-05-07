#!/usr/bin/env bash
set -e

echo "===== ENG-BMP9 peptide workflow bootstrap on AutoDL ====="

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK_ROOT="/root/autodl-tmp"
COMPLEXA_DIR="${WORK_ROOT}/Proteina-Complexa"
PFM_DATA="${WORK_ROOT}/PFM_data"

echo "PROJECT_DIR  = ${PROJECT_DIR}"
echo "COMPLEXA_DIR = ${COMPLEXA_DIR}"
echo "PFM_DATA     = ${PFM_DATA}"

echo ""
echo "===== 1. 创建 conda 环境 pepeng ====="
source /root/miniconda3/etc/profile.d/conda.sh

if conda env list | grep -q "^pepeng "; then
  echo "[OK] conda env pepeng already exists"
else
  conda create -y -n pepeng python=3.10
fi

conda activate pepeng

echo ""
echo "===== 2. 安装基础依赖 ====="
pip install -i http://mirrors.aliyun.com/pypi/simple --trusted-host mirrors.aliyun.com \
  numpy pandas biopython requests pyyaml matplotlib

echo ""
echo "===== 3. 获取 Proteina-Complexa 源码 ====="
cd "${WORK_ROOT}"

if [ ! -d "${COMPLEXA_DIR}" ]; then
  echo "[INFO] Downloading Proteina-Complexa dev zip..."
  rm -f Proteina-Complexa-dev.zip
  wget -O Proteina-Complexa-dev.zip https://github.com/NVIDIA-Digital-Bio/Proteina-Complexa/archive/refs/heads/dev.zip || true

  if [ ! -s Proteina-Complexa-dev.zip ]; then
    echo "[ERROR] Proteina-Complexa download failed."
    echo "请手动下载 https://github.com/NVIDIA-Digital-Bio/Proteina-Complexa 的 dev 分支 ZIP，上传到 /root/autodl-tmp/Proteina-Complexa-dev.zip 后重跑本脚本。"
    exit 1
  fi

  rm -rf proteina_complexa_src Proteina-Complexa
  mkdir -p proteina_complexa_src
  unzip -q Proteina-Complexa-dev.zip -d proteina_complexa_src
  SRC_DIR=$(find proteina_complexa_src -mindepth 1 -maxdepth 1 -type d | head -n 1)
  mv "$SRC_DIR" Proteina-Complexa
  rm -rf proteina_complexa_src
else
  echo "[OK] Proteina-Complexa already exists"
fi

echo ""
echo "===== 4. 安装 Proteina-Complexa UV 环境 ====="
cd "${COMPLEXA_DIR}"
chmod +x env/build_uv_env.sh

if [ ! -d ".venv" ]; then
  bash env/build_uv_env.sh
else
  echo "[OK] .venv already exists"
fi

source .venv/bin/activate

echo ""
echo "===== 5. 初始化并修正 .env 路径 ====="
complexa init || true
complexa init uv || true

mkdir -p "${PFM_DATA}"
mkdir -p "${COMPLEXA_DIR}/ckpts"
mkdir -p "${COMPLEXA_DIR}/.cache"

python - <<PY
from pathlib import Path

env_path = Path("${COMPLEXA_DIR}/.env")
if not env_path.exists():
    raise FileNotFoundError(env_path)

text = env_path.read_text()

replacements = {
    "LOCAL_CODE_PATH=/path/to/Proteina-Complexa": "LOCAL_CODE_PATH=${COMPLEXA_DIR}",
    "LOCAL_DATA_PATH=/path/to/PFM_data": "LOCAL_DATA_PATH=${PFM_DATA}",
    "LOCAL_CACHE_DIR=\${LOCAL_CODE_PATH}/.cache": "LOCAL_CACHE_DIR=${COMPLEXA_DIR}/.cache",
    "LOCAL_CHECKPOINT_PATH=\${LOCAL_CODE_PATH}/checkpoints": "LOCAL_CHECKPOINT_PATH=${COMPLEXA_DIR}/ckpts",
    "CKPT_PATH=\${LOCAL_CHECKPOINT_PATH}": "CKPT_PATH=${COMPLEXA_DIR}/ckpts",
}

for old, new in replacements.items():
    text = text.replace(old, new)

env_path.write_text(text)
print("[OK] .env fixed")
PY

complexa init uv --force || true
source env.sh || true

echo ""
echo "===== 6. 检查 GPU / torch / jax ====="
python - <<'PY'
import torch
print("torch:", torch.__version__)
print("cuda available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("gpu:", torch.cuda.get_device_name(0))

try:
    import jax
    print("jax:", jax.__version__)
    print("jax devices:", jax.devices())
except Exception as e:
    print("[WARN] jax check failed:", repr(e))
PY

echo ""
echo "===== 7. 下载 Complexa protein 权重 ====="
complexa download --complexa || true

echo ""
echo "===== 8. 下载 AlphaFold2 参数 ====="
# 交互菜单中 4 是 AlphaFold2 weights only
printf "4\nq\n" | complexa download || true

echo ""
echo "===== 9. 验证配置 ====="
complexa validate design configs/search_binder_local_pipeline.yaml || true

echo ""
echo "===== Bootstrap finished ====="
echo "下一步运行：bash scripts/10_run_all_lengths.sh"
