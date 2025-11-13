# AMR_Hpylori - Phân tích gen kháng thuốc Helicobacter pylori

Hệ thống phân tích gen kháng thuốc (Antimicrobial Resistance - AMR) cho vi khuẩn *Helicobacter pylori*.

## Giới thiệu

*Helicobacter pylori* là vi khuẩn gây bệnh dạ dày phổ biến, ảnh hưởng đến khoảng 50% dân số thế giới. Sự gia tăng tình trạng kháng thuốc của H. pylori là một thách thức lớn trong điều trị. Hệ thống này giúp phát hiện các mutations liên quan đến kháng thuốc trong genome của H. pylori.

## Các gen kháng thuốc được phân tích

| Gen | Thuốc | Mechanism | Mutations quan trọng |
|-----|-------|-----------|---------------------|
| **23S rRNA** | Clarithromycin | Target modification | A2142G, A2142C, A2143G |
| **gyrA** | Fluoroquinolones | Target modification | N87K, D91N, D91Y |
| **gyrB** | Fluoroquinolones | Target modification | D481N, R484K |
| **rdxA** | Metronidazole | Drug activation loss | Frameshift, nonsense |
| **frxA** | Metronidazole | Drug activation loss | Frameshift, nonsense |
| **pbp1** | Amoxicillin | Target modification | S414R, T556S, N562Y |
| **rpoB** | Rifampicin | Target modification | S531L, H526Y |

## Yêu cầu hệ thống

- Python 3.6 trở lên
- Bash shell
- Các công cụ cơ bản: `grep`, `awk`, `bc`

### Cài đặt Python packages (tùy chọn)

Các thư viện cần thiết nếu muốn mở rộng tính năng:
```bash
pip install biopython pandas numpy
```

## Cấu trúc thư mục

```
AMR_Hpylori/
├── data/
│   └── reference/
│       └── amr_genes.json          # Database gen kháng thuốc
├── scripts/
│   ├── amr_analysis.py              # Script phân tích AMR chính
│   └── run_pipeline.sh              # Pipeline hoàn chỉnh
├── results/                         # Thư mục kết quả
│   └── qc/                          # Kết quả quality control
├── logs/                            # Log files
├── qualitycontrol.sh                # Script kiểm tra chất lượng
└── README.md
```

## Cách sử dụng

### 1. Quick Start - Pipeline hoàn chỉnh

Sử dụng pipeline tự động để chạy cả QC và phân tích AMR:

```bash
# Phân tích file FASTA
./scripts/run_pipeline.sh -i sample.fasta -s HP001

# Phân tích file FASTQ
./scripts/run_pipeline.sh -i sample.fastq -s HP002 -t fastq

# Bỏ qua QC
./scripts/run_pipeline.sh -i sample.fasta -s HP003 -q
```

**Tham số:**
- `-i, --input`: File input (FASTA/FASTQ) - **bắt buộc**
- `-s, --sample`: Tên mẫu - **bắt buộc**
- `-t, --type`: Loại file (fasta/fastq) - mặc định: fasta
- `-q, --skip-qc`: Bỏ qua quality control
- `-o, --output`: Thư mục output - mặc định: results
- `-d, --database`: File database AMR

### 2. Quality Control riêng lẻ

```bash
# FASTA file
./qualitycontrol.sh sample.fasta

# FASTQ file
./qualitycontrol.sh sample.fastq fastq
```

### 3. Phân tích AMR riêng lẻ

```bash
# Phân tích cơ bản
python3 scripts/amr_analysis.py -i sample.fasta -s HP001

# Với nhiều options
python3 scripts/amr_analysis.py \
    -i sample.fasta \
    -s HP001 \
    -t fasta \
    -d data/reference/amr_genes.json \
    -o results \
    -f json txt
```

**Tham số:**
- `-i, --input`: File input - **bắt buộc**
- `-s, --sample`: Tên mẫu - **bắt buộc**
- `-t, --type`: Loại file (fasta/vcf) - mặc định: fasta
- `-d, --database`: Database AMR
- `-o, --output`: Thư mục output
- `-f, --format`: Định dạng báo cáo (json, txt, html)

## Kết quả đầu ra

### 1. Quality Control Report

File: `results/qc/qc_report_<sample>_<timestamp>.txt`

Chứa thông tin:
- Số lượng sequences/reads
- Độ dài trung bình
- GC content
- Kiểm tra ký tự hợp lệ
- Đánh giá chất lượng

### 2. AMR Analysis Report

#### JSON Report
File: `results/<sample>_amr_report_<timestamp>.json`

```json
{
  "sample_name": "HP001",
  "mutations_found": [
    {
      "gene": "23S_rRNA",
      "mutation": "A2142G",
      "resistance_level": "High",
      "antibiotics": ["Clarithromycin"],
      "mic_increase": ">256"
    }
  ],
  "resistance_profile": {
    "Clarithromycin": [...]
  },
  "summary": {
    "total_mutations": 1,
    "resistant_drugs": ["Clarithromycin"],
    "susceptible_drugs": [...]
  }
}
```

#### Text Report
File: `results/<sample>_amr_report_<timestamp>.txt`

Báo cáo dễ đọc với các phần:
- Thông tin mẫu
- Mutations phát hiện được
- Profile kháng thuốc
- Danh sách thuốc kháng/nhạy cảm

## Ví dụ

### Ví dụ 1: Phân tích một mẫu FASTA

```bash
# Tạo file FASTA mẫu
cat > test_sample.fasta << 'EOF'
>23S_rRNA_fragment
ATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC
GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA
EOF

# Chạy phân tích
./scripts/run_pipeline.sh -i test_sample.fasta -s TEST001
```

### Ví dụ 2: Phân tích nhiều mẫu

```bash
#!/bin/bash
for sample in samples/*.fasta; do
    sample_name=$(basename "$sample" .fasta)
    ./scripts/run_pipeline.sh -i "$sample" -s "$sample_name"
done
```

### Ví dụ 3: Chỉ chạy QC

```bash
for sample in samples/*.fasta; do
    ./qualitycontrol.sh "$sample"
done
```

## Database AMR

File `data/reference/amr_genes.json` chứa thông tin về:
- Các gen kháng thuốc đã biết
- Mutations cụ thể và vị trí
- Mức độ kháng thuốc (High/Moderate/Low)
- Mức tăng MIC (Minimum Inhibitory Concentration)
- Thuốc bị kháng

Bạn có thể cập nhật database này với các mutations mới khi có thông tin từ nghiên cứu.

## Cập nhật và mở rộng

### Thêm mutations mới

Chỉnh sửa file `data/reference/amr_genes.json`:

```json
"gyrA": {
  "mutations": {
    "NEW_MUTATION": {
      "position": 123,
      "wild_type": "A",
      "mutation": "G",
      "resistance_level": "High",
      "mic_increase": ">8"
    }
  }
}
```

### Thêm gen kháng thuốc mới

Thêm entry mới vào `resistance_genes` trong database JSON.

## Lưu ý

1. **Input file format**: Hỗ trợ FASTA và VCF. FASTQ đang trong quá trình phát triển.
2. **GC content**: H. pylori có GC content khoảng 38-39%. Nếu khác xa có thể là contamination.
3. **Reference sequence**: Cần có reference sequences cho các gen để so sánh chính xác.
4. **Coverage**: Kết quả chính xác nhất khi có coverage cao và chất lượng tốt.

## Troubleshooting

### Lỗi: "python3: command not found"
```bash
# Ubuntu/Debian
sudo apt-get install python3

# CentOS/RHEL
sudo yum install python3
```

### Lỗi: "bc: command not found"
```bash
# Ubuntu/Debian
sudo apt-get install bc

# CentOS/RHEL
sudo yum install bc
```

### Lỗi: Permission denied
```bash
chmod +x qualitycontrol.sh scripts/*.sh
```

## Tài liệu tham khảo

1. De Francesco V, et al. (2010). Worldwide H. pylori antibiotic resistance: a systematic review.
2. Megraud F, et al. (2013). Helicobacter pylori resistance to antibiotics in Europe.
3. WHO Global Priority List of Antibiotic-Resistant Bacteria (2017).

## Đóng góp

Mọi đóng góp đều được chào đón! Vui lòng:
1. Fork repository
2. Tạo branch mới cho feature
3. Commit changes
4. Push và tạo Pull Request

## License

MIT License - Xem file LICENSE để biết thêm chi tiết.

## Liên hệ

Nếu có vấn đề hoặc câu hỏi, vui lòng tạo Issue trên GitHub.

---

**Phiên bản:** 1.0.0
**Cập nhật:** 2025-11-13
