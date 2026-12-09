// src/cli.rs
// 표준 라이브러리 기반 커맨드라인 인터페이스(--vcf, --pdb, --out 등) 파서

use std::env;

#[derive(Clone, Debug)]
pub struct CliConfig {
    pub vcf_path: String,
    pub ref_fasta_path: String,
    pub sample_fasta_path: String,
    pub pdb_path: Option<String>,
    pub out_prefix: String,
    pub pop_size: usize,
    pub generations: usize,
    pub top_k: usize,
}

impl Default for CliConfig {
    fn default() -> Self {
        Self {
            vcf_path: "testdata/cohort_100k.vcf".to_string(),
            ref_fasta_path: "testdata/ref_720k.fasta".to_string(),
            sample_fasta_path: "testdata/sample_720k.fasta".to_string(),
            pdb_path: None,
            out_prefix: "novel_drug_candidates_report".to_string(),
            pop_size: 20_000,
            generations: 50,
            top_k: 5,
        }
    }
}

impl CliConfig {
    pub fn parse() -> Self {
        let mut cfg = Self::default();
        let args: Vec<String> = env::args().collect();
        let mut i = 1;

        while i < args.len() {
            match args[i].as_str() {
                "-h" | "--help" => {
                    Self::print_help();
                    std::process::exit(0);
                }
                "--vcf" if i + 1 < args.len() => {
                    cfg.vcf_path = args[i + 1].clone();
                    i += 2;
                }
                "--ref" if i + 1 < args.len() => {
                    cfg.ref_fasta_path = args[i + 1].clone();
                    i += 2;
                }
                "--fasta" if i + 1 < args.len() => {
                    cfg.sample_fasta_path = args[i + 1].clone();
                    i += 2;
                }
                "--pdb" if i + 1 < args.len() => {
                    cfg.pdb_path = Some(args[i + 1].clone());
                    i += 2;
                }
                "--out" if i + 1 < args.len() => {
                    cfg.out_prefix = args[i + 1].clone();
                    i += 2;
                }
                "--pop" if i + 1 < args.len() => {
                    cfg.pop_size = args[i + 1].parse().unwrap_or(cfg.pop_size);
                    i += 2;
                }
                "--gen" if i + 1 < args.len() => {
                    cfg.generations = args[i + 1].parse().unwrap_or(cfg.generations);
                    i += 2;
                }
                "--top" if i + 1 < args.len() => {
                    cfg.top_k = args[i + 1].parse().unwrap_or(cfg.top_k);
                    i += 2;
                }
                // 기존 방식(첫 번째 위치 인자로 VCF 경로만 넘긴 경우) 하위 호환 유지
                positional if !positional.starts_with('-') && i == 1 => {
                    cfg.vcf_path = positional.to_string();
                    i += 1;
                }
                unknown => {
                    eprintln!("[경고] 알 수 없는 CLI 옵션 무시됨: {}", unknown);
                    i += 1;
                }
            }
        }
        cfg
    }

    pub fn print_help() {
        println!(
            r#"bio-cipher-taegeuk-zeromul - 컨피덴셜 유전체 분석 및 다중 타겟 De Novo 신약 역설계 엔진

사용법:
  cargo run --release -- [옵션]

옵션:
  --vcf <PATH>     환자 유전 변이 VCF 파일 경로 (기본값: testdata/cohort_100k.vcf)
  --ref <PATH>     참조 유전체 FASTA 파일 경로 (기본값: testdata/ref_720k.fasta)
  --fasta <PATH>   환자 샘플 FASTA 파일 경로 (기본값: testdata/sample_720k.fasta)
  --pdb <PATH>     표적 단백질 3D 구조 PDB 파일 경로 (생략 시 내장 EGFR 활성 부위 사용)
  --out <PREFIX>   출력 리포트 접두사 (.csv 및 .sdf 생성, 기본값: novel_drug_candidates_report)
  --pop <NUM>      De Novo 진화 탐색 세대당 분자 개체수 (기본값: 20000)
  --gen <NUM>      De Novo 진화 세대 수 (기본값: 50)
  --top <NUM>      리포트에 저장할 상위 후보물질 개수 (기본값: 5)
  -h, --help       도움말 출력

실행 예시:
  cargo run --release -- --vcf patient.vcf --pdb target_protein.pdb --out result_egfr --pop 50000 --gen 100"#
        );
    }
}
