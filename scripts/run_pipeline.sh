#!/bin/bash

###############################################################################
# Complete AMR Analysis Pipeline for H. pylori
# Pipeline phân tích gen kháng thuốc hoàn chỉnh
#
# Sử dụng: ./run_pipeline.sh -i <input_file> -s <sample_name> [options]
#
# Ví dụ:
#   ./run_pipeline.sh -i sample.fasta -s HP001
#   ./run_pipeline.sh -i sample.fastq -s HP002 -t fastq -q
###############################################################################

set -e

# Màu sắc cho output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Hàm in log
log_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

log_step() {
    echo -e "${BLUE}[STEP]${NC} $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Biến mặc định
INPUT_FILE=""
SAMPLE_NAME=""
FILE_TYPE="fasta"
RUN_QC=true
OUTPUT_DIR="results"
DATABASE="data/reference/amr_genes.json"

# Hàm hiển thị usage
usage() {
    cat << EOF
Sử dụng: $0 -i <input_file> -s <sample_name> [options]

Tham số bắt buộc:
  -i, --input FILE       File input (FASTA/FASTQ)
  -s, --sample NAME      Tên mẫu

Tùy chọn:
  -t, --type TYPE        Loại file (fasta/fastq) [default: fasta]
  -q, --skip-qc          Bỏ qua bước quality control
  -o, --output DIR       Thư mục output [default: results]
  -d, --database FILE    File database AMR [default: data/reference/amr_genes.json]
  -h, --help             Hiển thị help

Ví dụ:
  $0 -i sample.fasta -s HP001
  $0 -i sample.fastq -s HP002 -t fastq
  $0 -i sample.fasta -s HP003 -q
EOF
    exit 1
}

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -i|--input)
            INPUT_FILE="$2"
            shift 2
            ;;
        -s|--sample)
            SAMPLE_NAME="$2"
            shift 2
            ;;
        -t|--type)
            FILE_TYPE="$2"
            shift 2
            ;;
        -q|--skip-qc)
            RUN_QC=false
            shift
            ;;
        -o|--output)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -d|--database)
            DATABASE="$2"
            shift 2
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Tham số không hợp lệ: $1"
            usage
            ;;
    esac
done

# Kiểm tra tham số bắt buộc
if [ -z "$INPUT_FILE" ] || [ -z "$SAMPLE_NAME" ]; then
    log_error "Thiếu tham số bắt buộc!"
    usage
fi

# Kiểm tra file tồn tại
if [ ! -f "$INPUT_FILE" ]; then
    log_error "File không tồn tại: $INPUT_FILE"
    exit 1
fi

if [ ! -f "$DATABASE" ]; then
    log_error "File database không tồn tại: $DATABASE"
    exit 1
fi

# Tìm đường dẫn script directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"

echo ""
echo "╔════════════════════════════════════════════════════════════╗"
echo "║     PIPELINE PHÂN TÍCH GEN KHÁNG THUỐC H. PYLORI          ║"
echo "╚════════════════════════════════════════════════════════════╝"
echo ""
log_info "Mẫu: $SAMPLE_NAME"
log_info "File input: $INPUT_FILE"
log_info "Loại file: $FILE_TYPE"
log_info "Output directory: $OUTPUT_DIR"
echo ""

# Tạo thư mục output
mkdir -p "$OUTPUT_DIR"

# Tạo file log
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG_FILE="$OUTPUT_DIR/${SAMPLE_NAME}_pipeline_${TIMESTAMP}.log"
exec > >(tee -a "$LOG_FILE")
exec 2>&1

# ============================================================================
# STEP 1: Quality Control
# ============================================================================
if [ "$RUN_QC" = true ]; then
    log_step "Step 1/2: Chạy Quality Control"
    echo "────────────────────────────────────────────────────────────"

    QC_SCRIPT="$PROJECT_DIR/qualitycontrol.sh"

    if [ -f "$QC_SCRIPT" ]; then
        chmod +x "$QC_SCRIPT"
        bash "$QC_SCRIPT" "$INPUT_FILE" "$FILE_TYPE"

        if [ $? -eq 0 ]; then
            log_info "✓ Quality Control hoàn thành"
        else
            log_error "Quality Control thất bại!"
            exit 1
        fi
    else
        log_warning "Không tìm thấy script QC: $QC_SCRIPT"
        log_warning "Bỏ qua bước Quality Control"
    fi
    echo ""
else
    log_info "Bỏ qua bước Quality Control (theo yêu cầu)"
    echo ""
fi

# ============================================================================
# STEP 2: AMR Analysis
# ============================================================================
log_step "Step 2/2: Phân tích gen kháng thuốc"
echo "────────────────────────────────────────────────────────────"

AMR_SCRIPT="$SCRIPT_DIR/amr_analysis.py"

if [ ! -f "$AMR_SCRIPT" ]; then
    log_error "Không tìm thấy script AMR: $AMR_SCRIPT"
    exit 1
fi

# Chạy phân tích AMR
log_info "Đang chạy phân tích AMR..."

# Kiểm tra Python
if ! command -v python3 &> /dev/null; then
    log_error "Python3 chưa được cài đặt!"
    exit 1
fi

# Chạy script Python
python3 "$AMR_SCRIPT" \
    -i "$INPUT_FILE" \
    -s "$SAMPLE_NAME" \
    -t "$FILE_TYPE" \
    -d "$DATABASE" \
    -o "$OUTPUT_DIR" \
    -f json txt

if [ $? -eq 0 ]; then
    log_info "✓ Phân tích AMR hoàn thành"
else
    log_error "Phân tích AMR thất bại!"
    exit 1
fi

echo ""

# ============================================================================
# Kết quả
# ============================================================================
echo ""
echo "╔════════════════════════════════════════════════════════════╗"
echo "║                    HOÀN THÀNH PIPELINE                     ║"
echo "╚════════════════════════════════════════════════════════════╝"
echo ""
log_info "Tất cả các bước đã hoàn thành thành công!"
log_info "Kết quả được lưu tại: $OUTPUT_DIR/"
log_info "Log file: $LOG_FILE"
echo ""

# Tìm và hiển thị file kết quả
RESULT_FILES=$(find "$OUTPUT_DIR" -name "${SAMPLE_NAME}_amr_report_*" -type f 2>/dev/null)
if [ -n "$RESULT_FILES" ]; then
    log_info "Các file kết quả:"
    echo "$RESULT_FILES" | while read -r file; do
        echo "  - $file"
    done
fi

echo ""
log_info "═══ HOÀN TẤT ═══"
echo ""

exit 0
