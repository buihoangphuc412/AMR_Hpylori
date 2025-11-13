#!/usr/bin/env python3
"""
AMR Analysis for Helicobacter pylori
Phân tích gen kháng thuốc của vi khuẩn H. pylori

Author: AMR_Hpylori Project
Date: 2025
"""

import os
import sys
import json
import argparse
import logging
from datetime import datetime
from pathlib import Path
import re
from collections import defaultdict

class AMRAnalyzer:
    """Lớp phân tích gen kháng thuốc AMR cho H. pylori"""

    def __init__(self, database_path, output_dir):
        """
        Khởi tạo AMRAnalyzer

        Args:
            database_path: Đường dẫn đến file database AMR (JSON)
            output_dir: Thư mục output cho kết quả
        """
        self.database_path = database_path
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)

        # Load database
        with open(database_path, 'r', encoding='utf-8') as f:
            self.amr_db = json.load(f)

        self.resistance_genes = self.amr_db.get('resistance_genes', {})

        # Setup logging
        self.setup_logging()

    def setup_logging(self):
        """Thiết lập logging"""
        log_dir = Path('logs')
        log_dir.mkdir(exist_ok=True)

        timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
        log_file = log_dir / f'amr_analysis_{timestamp}.log'

        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler(log_file),
                logging.StreamHandler(sys.stdout)
            ]
        )
        self.logger = logging.getLogger(__name__)

    def read_fasta(self, fasta_file):
        """
        Đọc file FASTA

        Args:
            fasta_file: Đường dẫn đến file FASTA

        Returns:
            dict: Dictionary với key là sequence ID và value là sequence
        """
        sequences = {}
        current_id = None
        current_seq = []

        try:
            with open(fasta_file, 'r') as f:
                for line in f:
                    line = line.strip()
                    if line.startswith('>'):
                        if current_id:
                            sequences[current_id] = ''.join(current_seq)
                        current_id = line[1:].split()[0]
                        current_seq = []
                    else:
                        current_seq.append(line)

                if current_id:
                    sequences[current_id] = ''.join(current_seq)

        except Exception as e:
            self.logger.error(f"Lỗi khi đọc file FASTA {fasta_file}: {e}")
            return {}

        return sequences

    def read_vcf(self, vcf_file):
        """
        Đọc file VCF (Variant Call Format)

        Args:
            vcf_file: Đường dẫn đến file VCF

        Returns:
            list: Danh sách các variants
        """
        variants = []

        try:
            with open(vcf_file, 'r') as f:
                for line in f:
                    if line.startswith('#'):
                        continue

                    parts = line.strip().split('\t')
                    if len(parts) >= 5:
                        variant = {
                            'chrom': parts[0],
                            'pos': int(parts[1]),
                            'ref': parts[3],
                            'alt': parts[4],
                            'quality': parts[5] if len(parts) > 5 else '.'
                        }
                        variants.append(variant)

        except Exception as e:
            self.logger.error(f"Lỗi khi đọc file VCF {vcf_file}: {e}")
            return []

        return variants

    def translate_codon(self, codon):
        """
        Dịch mã codon sang amino acid

        Args:
            codon: Chuỗi 3 nucleotides

        Returns:
            str: Amino acid tương ứng
        """
        codon_table = {
            'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
            'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
            'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
            'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
            'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
            'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
            'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
            'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
            'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
            'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
            'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
            'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
            'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
            'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
            'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
            'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
        }

        codon = codon.upper()
        return codon_table.get(codon, 'X')

    def find_mutations_in_sequence(self, gene_name, query_seq, ref_seq=None):
        """
        Tìm mutations trong sequence so với reference

        Args:
            gene_name: Tên gen
            query_seq: Sequence cần phân tích
            ref_seq: Reference sequence (nếu có)

        Returns:
            list: Danh sách mutations tìm thấy
        """
        mutations_found = []

        if gene_name not in self.resistance_genes:
            return mutations_found

        gene_info = self.resistance_genes[gene_name]
        known_mutations = gene_info.get('mutations', {})

        # Nếu không có ref_seq, chỉ tìm các mutations đã biết trong query_seq
        for mut_name, mut_info in known_mutations.items():
            # Xử lý point mutations
            if 'position' in mut_info:
                pos = mut_info['position']
                expected_mut = mut_info['mutation']

                # Kiểm tra nếu có nucleotide mutation
                if len(query_seq) >= pos:
                    if query_seq[pos-1].upper() == expected_mut.upper():
                        mutations_found.append({
                            'gene': gene_name,
                            'mutation': mut_name,
                            'type': 'point_mutation',
                            'resistance_level': mut_info.get('resistance_level', 'Unknown'),
                            'antibiotics': gene_info.get('antibiotics', []),
                            'mic_increase': mut_info.get('mic_increase', 'Unknown')
                        })

        return mutations_found

    def analyze_sample(self, input_file, sample_name, file_type='fasta'):
        """
        Phân tích một mẫu

        Args:
            input_file: File input (FASTA hoặc VCF)
            sample_name: Tên mẫu
            file_type: Loại file ('fasta' hoặc 'vcf')

        Returns:
            dict: Kết quả phân tích
        """
        self.logger.info(f"Bắt đầu phân tích mẫu: {sample_name}")

        results = {
            'sample_name': sample_name,
            'input_file': str(input_file),
            'analysis_date': datetime.now().isoformat(),
            'mutations_found': [],
            'resistance_profile': defaultdict(list),
            'summary': {
                'total_mutations': 0,
                'resistant_drugs': [],
                'susceptible_drugs': []
            }
        }

        if file_type == 'fasta':
            sequences = self.read_fasta(input_file)

            # Phân tích từng sequence
            for seq_id, seq in sequences.items():
                self.logger.info(f"Phân tích sequence: {seq_id}")

                # Kiểm tra với từng gen kháng thuốc
                for gene_name in self.resistance_genes.keys():
                    mutations = self.find_mutations_in_sequence(gene_name, seq)

                    for mut in mutations:
                        results['mutations_found'].append(mut)
                        for antibiotic in mut['antibiotics']:
                            results['resistance_profile'][antibiotic].append({
                                'gene': mut['gene'],
                                'mutation': mut['mutation'],
                                'level': mut['resistance_level']
                            })

        elif file_type == 'vcf':
            variants = self.read_vcf(input_file)

            # Phân tích variants
            for variant in variants:
                # Logic phân tích variant
                pass

        # Tạo summary
        results['summary']['total_mutations'] = len(results['mutations_found'])
        results['summary']['resistant_drugs'] = list(results['resistance_profile'].keys())

        # Xác định các thuốc còn nhạy cảm
        all_antibiotics = set()
        for gene_info in self.resistance_genes.values():
            all_antibiotics.update(gene_info.get('antibiotics', []))

        results['summary']['susceptible_drugs'] = list(
            all_antibiotics - set(results['summary']['resistant_drugs'])
        )

        self.logger.info(f"Hoàn thành phân tích mẫu: {sample_name}")
        return results

    def generate_report(self, results, output_format='json'):
        """
        Tạo báo cáo kết quả

        Args:
            results: Kết quả phân tích
            output_format: Định dạng output ('json', 'txt', 'html')

        Returns:
            str: Đường dẫn đến file báo cáo
        """
        sample_name = results['sample_name']
        timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')

        if output_format == 'json':
            output_file = self.output_dir / f'{sample_name}_amr_report_{timestamp}.json'
            with open(output_file, 'w', encoding='utf-8') as f:
                json.dump(results, f, indent=2, ensure_ascii=False)

        elif output_format == 'txt':
            output_file = self.output_dir / f'{sample_name}_amr_report_{timestamp}.txt'
            with open(output_file, 'w', encoding='utf-8') as f:
                f.write(f"=== BÁO CÁO PHÂN TÍCH GEN KHÁNG THUỐC H. PYLORI ===\n\n")
                f.write(f"Tên mẫu: {sample_name}\n")
                f.write(f"Ngày phân tích: {results['analysis_date']}\n")
                f.write(f"File input: {results['input_file']}\n\n")

                f.write(f"=== KẾT QUẢ ===\n")
                f.write(f"Tổng số mutations: {results['summary']['total_mutations']}\n\n")

                if results['mutations_found']:
                    f.write(f"=== MUTATIONS PHÁT HIỆN ===\n")
                    for mut in results['mutations_found']:
                        f.write(f"\nGen: {mut['gene']}\n")
                        f.write(f"  Mutation: {mut['mutation']}\n")
                        f.write(f"  Mức độ kháng: {mut['resistance_level']}\n")
                        f.write(f"  Kháng thuốc: {', '.join(mut['antibiotics'])}\n")
                        f.write(f"  Tăng MIC: {mut['mic_increase']}\n")

                f.write(f"\n=== PROFILE KHÁNG THUỐC ===\n")
                if results['summary']['resistant_drugs']:
                    f.write(f"\nThuốc kháng ({len(results['summary']['resistant_drugs'])}):\n")
                    for drug in results['summary']['resistant_drugs']:
                        f.write(f"  - {drug}\n")
                        for info in results['resistance_profile'][drug]:
                            f.write(f"      * {info['gene']}: {info['mutation']} ({info['level']})\n")

                if results['summary']['susceptible_drugs']:
                    f.write(f"\nThuốc nhạy cảm ({len(results['summary']['susceptible_drugs'])}):\n")
                    for drug in results['summary']['susceptible_drugs']:
                        f.write(f"  - {drug}\n")

        self.logger.info(f"Đã tạo báo cáo: {output_file}")
        return str(output_file)


def main():
    """Hàm main"""
    parser = argparse.ArgumentParser(
        description='Phân tích gen kháng thuốc của H. pylori',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Ví dụ sử dụng:
  python amr_analysis.py -i sample.fasta -s sample01 -t fasta
  python amr_analysis.py -i variants.vcf -s sample02 -t vcf -f json txt
        """
    )

    parser.add_argument('-i', '--input', required=True,
                        help='File input (FASTA hoặc VCF)')
    parser.add_argument('-s', '--sample', required=True,
                        help='Tên mẫu')
    parser.add_argument('-t', '--type', default='fasta',
                        choices=['fasta', 'vcf'],
                        help='Loại file input (default: fasta)')
    parser.add_argument('-d', '--database',
                        default='data/reference/amr_genes.json',
                        help='File database AMR (default: data/reference/amr_genes.json)')
    parser.add_argument('-o', '--output', default='results',
                        help='Thư mục output (default: results)')
    parser.add_argument('-f', '--format', nargs='+',
                        default=['json', 'txt'],
                        choices=['json', 'txt', 'html'],
                        help='Định dạng output (default: json txt)')

    args = parser.parse_args()

    # Kiểm tra file input
    if not os.path.exists(args.input):
        print(f"Lỗi: Không tìm thấy file input: {args.input}")
        sys.exit(1)

    # Kiểm tra file database
    if not os.path.exists(args.database):
        print(f"Lỗi: Không tìm thấy file database: {args.database}")
        sys.exit(1)

    # Khởi tạo analyzer
    analyzer = AMRAnalyzer(args.database, args.output)

    # Phân tích mẫu
    results = analyzer.analyze_sample(args.input, args.sample, args.type)

    # Tạo báo cáo
    for fmt in args.format:
        analyzer.generate_report(results, fmt)

    print(f"\n✓ Hoàn thành phân tích mẫu: {args.sample}")
    print(f"✓ Tìm thấy {results['summary']['total_mutations']} mutations")
    print(f"✓ Kháng {len(results['summary']['resistant_drugs'])} loại thuốc")
    print(f"✓ Kết quả được lưu tại: {args.output}/")


if __name__ == '__main__':
    main()
