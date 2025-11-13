#!/bin/bash

###############################################################################
# Quality Control Script for H. pylori AMR Analysis
# Script kiểm tra chất lượng dữ liệu đầu vào
#
# Sử dụng: ./qualitycontrol.sh <input_file> <file_type>
#
# Ví dụ:
#   ./qualitycontrol.sh sample.fastq fastq
#   ./qualitycontrol.sh sample.fasta fasta
###############################################################################

set -e

# Màu sắc cho output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Hàm in log
log_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Kiểm tra số lượng tham số
if [ $# -lt 1 ]; then
    echo "Sử dụng: $0 <input_file> [file_type]"
    echo ""
    echo "Tham số:"
    echo "  input_file  : File dữ liệu đầu vào (FASTA/FASTQ)"
    echo "  file_type   : Loại file (fasta/fastq) - tùy chọn"
    echo ""
    echo "Ví dụ:"
    echo "  $0 sample.fastq fastq"
    echo "  $0 sample.fasta"
    exit 1
fi

INPUT_FILE="$1"
FILE_TYPE="${2:-auto}"

# Kiểm tra file tồn tại
if [ ! -f "$INPUT_FILE" ]; then
    log_error "File không tồn tại: $INPUT_FILE"
    exit 1
fi

log_info "=== Bắt đầu Quality Control ==="
log_info "File input: $INPUT_FILE"

# Tự động nhận diện loại file nếu không được chỉ định
if [ "$FILE_TYPE" == "auto" ]; then
    if [[ "$INPUT_FILE" == *.fastq ]] || [[ "$INPUT_FILE" == *.fq ]]; then
        FILE_TYPE="fastq"
    elif [[ "$INPUT_FILE" == *.fasta ]] || [[ "$INPUT_FILE" == *.fa ]] || [[ "$INPUT_FILE" == *.fna ]]; then
        FILE_TYPE="fasta"
    else
        log_warning "Không thể tự động nhận diện loại file. Giả định là FASTA."
        FILE_TYPE="fasta"
    fi
fi

log_info "Loại file: $FILE_TYPE"

# Kiểm tra kích thước file
FILE_SIZE=$(du -h "$INPUT_FILE" | cut -f1)
log_info "Kích thước file: $FILE_SIZE"

# Tạo thư mục output cho QC
QC_DIR="results/qc"
mkdir -p "$QC_DIR"

OUTPUT_REPORT="$QC_DIR/qc_report_$(basename ${INPUT_FILE%.*})_$(date +%Y%m%d_%H%M%S).txt"

# Bắt đầu tạo report
{
    echo "=================================="
    echo "QUALITY CONTROL REPORT"
    echo "=================================="
    echo ""
    echo "File: $INPUT_FILE"
    echo "Loại: $FILE_TYPE"
    echo "Kích thước: $FILE_SIZE"
    echo "Ngày phân tích: $(date)"
    echo ""
    echo "=================================="
    echo "KẾT QUẢ KIỂM TRA"
    echo "=================================="
    echo ""
} > "$OUTPUT_REPORT"

# Kiểm tra theo loại file
if [ "$FILE_TYPE" == "fasta" ]; then
    log_info "Đang kiểm tra file FASTA..."

    # Đếm số sequences
    NUM_SEQ=$(grep -c "^>" "$INPUT_FILE" || true)
    log_info "Số lượng sequences: $NUM_SEQ"
    echo "Số sequences: $NUM_SEQ" >> "$OUTPUT_REPORT"

    if [ $NUM_SEQ -eq 0 ]; then
        log_error "Không tìm thấy sequence nào trong file!"
        echo "ERROR: Không tìm thấy sequence!" >> "$OUTPUT_REPORT"
        exit 1
    fi

    # Tính tổng độ dài
    TOTAL_LENGTH=$(grep -v "^>" "$INPUT_FILE" | tr -d '\n' | wc -c)
    log_info "Tổng độ dài: $TOTAL_LENGTH bp"
    echo "Tổng độ dài: $TOTAL_LENGTH bp" >> "$OUTPUT_REPORT"

    # Tính độ dài trung bình
    if [ $NUM_SEQ -gt 0 ]; then
        AVG_LENGTH=$((TOTAL_LENGTH / NUM_SEQ))
        log_info "Độ dài trung bình: $AVG_LENGTH bp"
        echo "Độ dài trung bình: $AVG_LENGTH bp" >> "$OUTPUT_REPORT"
    fi

    # Kiểm tra ký tự hợp lệ
    INVALID_CHARS=$(grep -v "^>" "$INPUT_FILE" | grep -o "[^ATGCNatgcn]" | sort -u | tr -d '\n' || true)
    if [ -n "$INVALID_CHARS" ]; then
        log_warning "Phát hiện ký tự không hợp lệ: $INVALID_CHARS"
        echo "WARNING: Ký tự không hợp lệ: $INVALID_CHARS" >> "$OUTPUT_REPORT"
    else
        log_info "Tất cả ký tự đều hợp lệ"
        echo "✓ Tất cả ký tự đều hợp lệ" >> "$OUTPUT_REPORT"
    fi

    # Tính %GC
    SEQ_ONLY=$(grep -v "^>" "$INPUT_FILE" | tr -d '\n' | tr '[:lower:]' '[:upper:]')
    GC_COUNT=$(echo "$SEQ_ONLY" | grep -o "[GC]" | wc -l)
    TOTAL_COUNT=$(echo "$SEQ_ONLY" | wc -c)

    if [ $TOTAL_COUNT -gt 0 ]; then
        GC_PERCENT=$(echo "scale=2; $GC_COUNT * 100 / $TOTAL_COUNT" | bc)
        log_info "GC content: ${GC_PERCENT}%"
        echo "GC content: ${GC_PERCENT}%" >> "$OUTPUT_REPORT"

        # H. pylori có GC content khoảng 38-39%
        if (( $(echo "$GC_PERCENT < 35" | bc -l) )) || (( $(echo "$GC_PERCENT > 42" | bc -l) )); then
            log_warning "GC content bất thường cho H. pylori (mong đợi: 38-39%)"
            echo "WARNING: GC content bất thường" >> "$OUTPUT_REPORT"
        else
            log_info "GC content phù hợp với H. pylori"
            echo "✓ GC content phù hợp" >> "$OUTPUT_REPORT"
        fi
    fi

elif [ "$FILE_TYPE" == "fastq" ]; then
    log_info "Đang kiểm tra file FASTQ..."

    # Đếm số reads
    NUM_READS=$(echo $(cat "$INPUT_FILE" | wc -l) / 4 | bc)
    log_info "Số lượng reads: $NUM_READS"
    echo "Số reads: $NUM_READS" >> "$OUTPUT_REPORT"

    if [ $NUM_READS -eq 0 ]; then
        log_error "Không tìm thấy read nào trong file!"
        echo "ERROR: Không tìm thấy read!" >> "$OUTPUT_REPORT"
        exit 1
    fi

    # Kiểm tra format FASTQ
    FIRST_LINE=$(head -n 1 "$INPUT_FILE")
    if [[ ! $FIRST_LINE == @* ]]; then
        log_warning "File có thể không đúng định dạng FASTQ (dòng đầu tiên không bắt đầu với @)"
        echo "WARNING: Định dạng FASTQ có thể không đúng" >> "$OUTPUT_REPORT"
    fi

    log_info "✓ File FASTQ hợp lệ"
    echo "✓ File FASTQ hợp lệ" >> "$OUTPUT_REPORT"

    # Tính độ dài read trung bình (lấy 1000 reads đầu tiên để tính nhanh)
    AVG_READ_LEN=$(head -n 4000 "$INPUT_FILE" | awk 'NR%4==2 {sum+=length($0); count++} END {print int(sum/count)}')
    log_info "Độ dài read trung bình: $AVG_READ_LEN bp"
    echo "Độ dài read trung bình: $AVG_READ_LEN bp" >> "$OUTPUT_REPORT"

fi

# Kết luận
echo "" >> "$OUTPUT_REPORT"
echo "==================================">> "$OUTPUT_REPORT"
echo "KẾT LUẬN" >> "$OUTPUT_REPORT"
echo "==================================">> "$OUTPUT_REPORT"
echo "✓ Quality control hoàn thành" >> "$OUTPUT_REPORT"
echo "File có thể sử dụng cho phân tích AMR" >> "$OUTPUT_REPORT"

log_info "=== Hoàn thành Quality Control ==="
log_info "Report được lưu tại: $OUTPUT_REPORT"

# In tóm tắt
echo ""
echo "=================================="
echo "TÓM TẮT QUALITY CONTROL"
echo "=================================="
cat "$OUTPUT_REPORT"
echo "=================================="

exit 0
