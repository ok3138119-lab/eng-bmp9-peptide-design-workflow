#!/usr/bin/env bash
# =============================================================================
# 05_design_peptides.sh
# =============================================================================
# 调用 Proteina-Complexa 对靶标蛋白设计候选多肽 binder。
#
# 用法示例：
#   bash scripts/05_design_peptides.sh \
#     --target  outputs/barnase_prep/design_input.pdb \
#     --hotspot "A57,A100,A110,A109,A81" \
#     --chain   A \
#     --outdir  outputs/designs_barnase \
#     --n       50
#
# 参数说明：
#   --target   靶标复合物 PDB 文件（必须）
#   --hotspot  热点残基列表，格式 "链残基号,..."，如 "A57,A100,A110"
#   --chain    靶标链 ID，默认 A
#   --outdir   输出目录，默认 outputs/designs
#   --n        生成候选数量，默认 50
#   --complexa Proteina-Complexa 仓库路径，默认 ~/autodl-tmp/Proteina-Complexa
#   --ckpt     模型权重目录，默认 ~/autodl-tmp/ckpts
# =============================================================================

set -euo pipefail

TARGET=""
HOTSPOT=""
CHAIN="A"
OUTDIR="outputs/designs"
N_DESIGNS=50
COMPLEXA_DIR="${HOME}/autodl-tmp/Proteina-Complexa"
CKPT_DIR="${HOME}/autodl-tmp/ckpts"

while [[ $# -gt 0 ]]; do
    case $1 in
        --target)   TARGET="$2";       shift 2 ;;
        --hotspot)  HOTSPOT="$2";      shift 2 ;;
        --chain)    CHAIN="$2";        shift 2 ;;
        --outdir)   OUTDIR="$2";       shift 2 ;;
        --n)        N_DESIGNS="$2";    shift 2 ;;
        --complexa) COMPLEXA_DIR="$2"; shift 2 ;;
        --ckpt)     CKPT_DIR="$2";     shift 2 ;;
        -h|--help)
            sed -n '2,40p' "$0" | grep '^#' | sed 's/^# \?//'
            exit 0 ;;
        *) echo "[ERROR] Unknown argument: $1"; exit 1 ;;
    esac
done

if [[ -z "$TARGET" ]]; then
    echo "[ERROR] --target is required. Use --help to see usage."
    exit 1
fi

if [[ ! -f "$TARGET" ]]; then
    echo "[ERROR] Target PDB not found: $TARGET"
    exit 1
fi

if [[ ! -d "$COMPLEXA_DIR" ]]; then
    echo "[ERROR] Proteina-Complexa directory not found: $COMPLEXA_DIR"
    echo "        Clone it first:"
    echo "        git clone https://github.com/NVIDIA-Digital-Bio/Proteina-Complexa.git"
    exit 1
fi

# 查找权重文件（兼容直接放置和 HuggingFace snapshot 两种目录结构）
CKPT_FILE="${CKPT_DIR}/complexa.ckpt"
AE_CKPT_FILE="${CKPT_DIR}/complexa_ae.ckpt"

if [[ ! -f "$CKPT_FILE" ]]; then
    HF_CKPT=$(find "${CKPT_DIR}" -name "complexa.ckpt" 2>/dev/null | head -1)
    if [[ -n "$HF_CKPT" ]]; then
        CKPT_FILE="$HF_CKPT"
        AE_CKPT_FILE="$(dirname "$HF_CKPT")/complexa_ae.ckpt"
    else
        echo "[ERROR] Model weights not found. Expected: $CKPT_FILE"
        echo "        Download:"
        echo "        python3 -c \"from huggingface_hub import snapshot_download; snapshot_download('nvidia/NV-Proteina-Complexa-Protein-Target-160M-v1', local_dir='${CKPT_DIR}/proteina_complexa')\""
        exit 1
    fi
fi

TASK_NAME="$(basename "${TARGET%.pdb}")_n${N_DESIGNS}"
mkdir -p "$OUTDIR"

echo "=============================================="
echo " Proteina-Complexa 多肽设计"
echo "=============================================="
echo "  靶标 PDB  : $TARGET"
echo "  热点残基  : ${HOTSPOT:-（未指定，使用全界面）}"
echo "  靶标链    : $CHAIN"
echo "  生成数量  : $N_DESIGNS"
echo "  输出目录  : $OUTDIR"
echo "  模型权重  : $CKPT_FILE"
echo "=============================================="

cd "$COMPLEXA_DIR"

if [[ ! -f ".venv/bin/activate" ]]; then
    echo "[ERROR] Virtual environment not found at ${COMPLEXA_DIR}/.venv"
    echo "        Run: bash env/build_uv_env.sh"
    exit 1
fi

source .venv/bin/activate
echo "[OK] Activated venv: $(which python)"

# 生成靶标配置 YAML
TASK_YAML="${COMPLEXA_DIR}/configs/design_tasks/${TASK_NAME}.yaml"

if [[ -n "$HOTSPOT" ]]; then
    HOTSPOT_YAML=$(echo "$HOTSPOT" | tr ',' '\n' | sed 's/^/    - /')
    HOTSPOT_BLOCK="hotspot_res:\n${HOTSPOT_YAML}"
else
    HOTSPOT_BLOCK="# hotspot_res: []"
fi

cat > "$TASK_YAML" << YAML
# 自动生成 — $(date +%Y-%m-%d)
task_name: ${TASK_NAME}
target_pdb: ${TARGET}
target_chain: ${CHAIN}
$(echo -e "$HOTSPOT_BLOCK")
YAML

echo "[OK] Task config: $TASK_YAML"

python -m complexa.design \
    configs/search_binder_local_pipeline.yaml \
    ++run_name="${TASK_NAME}" \
    ++generation.task_name="${TASK_NAME}" \
    ++ckpt_path="$(dirname "$CKPT_FILE")" \
    ++ckpt_name="$(basename "$CKPT_FILE")" \
    ++autoencoder_ckpt_path="${AE_CKPT_FILE}" \
    ++generation.num_designs="${N_DESIGNS}" \
    ++gen_njobs=1 \
    ++eval_njobs=1 \
    2>&1 | tee "${OUTDIR}/design_log.txt"

echo ""
echo "[DONE] Results in: ${OUTDIR}"
echo "       Next: python3 scripts/07_decode_sequences.py -i <results.csv> -o <decoded.csv>"
