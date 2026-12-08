# testdata
# ├── cohort_100k.vcf           환자 유전 변이(SNP) 100,008개가 기록된 표준 생명정보학 텍스트 파일입니다. (0/0, 0/1, 1/1 유전형 정보 포함, 약 4.5 MB)
# │                             It is a standard bioinformatics text file containing 100,008 patient genetic variants (SNPs), including genotype information (0/0, 0/1, 1/1).
# ├── cohort_100k.vcf.tgdna     위 cohort_100k.vcf를 72트릿(128비트) 블록 1,389개로 압축·암호화한 결과물입니다. (약 22 KB, 복호화 없이 즉시 무곱셈 PRS 연산 가능)
# │                             It is the compressed and encrypted output of the cohort_100k.vcf above, packed into 1,389 blocks of 72 trits (128-bit) each (approx. 22 KB, enabling direct multiplication-free PRS computation without decryption).#
# ├── ref_720k.fasta            변이를 비교하기 위한 기준(표준) 유전체 염기서열 720,000 bp입니다. (A, T, G, C 문자열로 구성된 대조군)
# │                             It is a 720,000 bp reference (standard) genome sequence used for variant comparison (a control sequence composed of A, T, G, and C bases).
# ├── sample_720k.fasta         기준 유전체와 비교할 환자(샘플)의 실제 DNA 염기서열 720,000 bp입니다. (일부 지점에 전이·전환 돌연변이 포함)
# │                             It is a 720,000 bp actual DNA sequence from a patient (sample) to be compared against the reference genome (containing transition and transversion mutations at specific sites).
# └── sample_720k.tgdna         ref_720k.fasta와 sample_720k.fasta를 대조해 일치(0), 전이 변이(+1), 전환 변이(-1)로 차분 인코딩한 뒤 10,000개의 128비트 암호화 블록으로 저장한 파일입니다. (약 160 KB)
#                               It is a file (~160 KB) created by comparing ref_720k.fasta and sample_720k.fasta, differentially encoding them into matches (0), transition mutations (+1), and transversion mutations (-1), and storing the result as 10,000 encrypted 128-bit blocks.

import os
import random

def generate_vcf_testdata(
    filename: str = "cohort_sample_100k.vcf",
    num_snps: int = 72 * 1389,  #100_008. 변이 10만개. 72의 배수로 설정하면 패딩 없는 정확한 벤치마크 가능
    seed: int = 20261208
) -> None:
    """
    Rust의 convert_vcf_to_tgdna() 파서와 호환되는 표준 VCFv4.2 테스트 데이터 생성
    - GT 분포: 0/0 (참조 동형접합, -1), 0/1 (이형접합, 0), 1/1 (변이 동형접합, +1)
    """
    rng = random.Random(seed)
    chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    bases = ["A", "T", "G", "C"]
    genotypes = ["0/0", "0/1", "1/1"]
    # 실제 인간 유전체 변이 빈도와 유사하게 가중치 부여 (참조 70%, 이형 20%, 동형변이 10%)
    gt_weights = [0.70, 0.20, 0.10]

    with open(filename, "w", encoding="utf-8") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##source=bio-cipher-taegeuk-zeromul-generator\n")
        f.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_001\n")

        snps_per_chrom = max(1, num_snps // len(chroms))
        written = 0

        for c_idx, chrom in enumerate(chroms):
            pos = 10_000
            target = num_snps - written if c_idx == len(chroms) - 1 else snps_per_chrom

            for _ in range(target):
                pos += rng.randint(50, 2500)
                ref = rng.choice(bases)
                alt = rng.choice([b for b in bases if b != ref])
                gt = rng.choices(genotypes, weights=gt_weights, k=1)[0]
                rs_id = f"rs{1000000 + written}"

                f.write(f"{chrom}\t{pos}\t{rs_id}\t{ref}\t{alt}\t99\tPASS\t.\tGT:DP\t{gt}:30\n")
                written += 1

    size_mb = os.path.getsize(filename) / (1024 * 1024)
    print(f"[VCF 생성 완료] {filename} | 총 변이(SNP): {written:,}개 | 파일 크기: {size_mb:.2f} MB")


def generate_fasta_testdata(
    ref_filename: str = "reference_seq.fasta",
    sample_filename: str = "patient_seq.fasta",
    seq_length: int = 720_000,  # 10,000 블록 (72bp x 10,000)
    mutation_rate: float = 0.01, # 1% 변이율 (전이/전환 변이 포함)
    seed: int = 20261208
) -> None:
    """
    Rust의 convert_fasta_diff_to_tgdna() 파서와 호환되는 참조(Reference) 및 환자(Sample) FASTA 생성
    """
    rng = random.Random(seed)
    bases = ["A", "T", "G", "C"]
    transitions = {"A": "G", "G": "A", "C": "T", "T": "C"}

    ref_seq = [rng.choice(bases) for _ in range(seq_length)]
    sample_seq = list(ref_seq)

    mut_count = 0
    for i in range(seq_length):
        if rng.random() < mutation_rate:
            mut_count += 1
            if rng.random() < 0.65:
                # 전이 변이 (Transition -> Trit::Pos)
                sample_seq[i] = transitions[ref_seq[i]]
            else:
                # 전환 변이 (Transversion -> Trit::Neg)
                r = ref_seq[i]
                t = transitions[r]
                sample_seq[i] = rng.choice([b for b in bases if b not in (r, t)])

    def write_fasta(path: str, header: str, seq_list: list[str], line_width: int = 80):
        with open(path, "w", encoding="utf-8") as f:
            f.write(f">{header}\n")
            for start in range(0, len(seq_list), line_width):
                f.write("".join(seq_list[start:start + line_width]) + "\n")

    write_fasta(ref_filename, "chr1_ref GRCh38_simulated", ref_seq)
    write_fasta(sample_filename, "chr1_patient_001 simulated", sample_seq)

    ref_mb = os.path.getsize(ref_filename) / (1024 * 1024)
    print(f"[FASTA 생성 완료] {ref_filename}, {sample_filename} | 길이: {seq_length:,} bp (변이: {mut_count:,}개) | 크기: {ref_mb:.2f} MB")


if __name__ == "__main__":
    os.makedirs("testdata", exist_ok=True)
    # 1. 100,008개 SNP VCF 생성 (약 4.5 MB 텍스트 -> .tgdna 변환 시 약 22 KB로 200배 이상 압축)
    #    Generate a VCF with 100,008 SNPs (~4.5 MB text -> >200x compression to ~22 KB upon conversion to .tgdna)
    generate_vcf_testdata("testdata/cohort_100k.vcf", num_snps=100_008)

    # 2. 72만 bp FASTA 참조/샘플 쌍 생성
    #    Generate a 720,000 bp (720k bp) FASTA reference/sample pair
    generate_fasta_testdata("testdata/ref_720k.fasta", "testdata/sample_720k.fasta", seq_length=720_000)
