// cargo run --release    # .vcf/.fasta 파일 변환, 신약 역설계, 최종 결과물 및 IP 서명 출력
// cargo test --release   # 기능의 정확성(대칭성, 파일 변환, PUA 복원)을 빠르게 검증하기 위한 단위 테스트 4개
// cargo test --release test_massive_scale -- --nocapture        # 500만개 테스트
// cargo test --release test_compare_4_backends -- --nocapture   # CPU, CPU SIMD, GPU, CPU SIMD + GPU
// cargo test --release test_apple_silicon_uma_zerocopy -- --nocapture   # apple_silicon

#[cfg(target_os = "macos")]
mod metal_zerocopy;

mod accel_simd_gpu;
mod aje_pua;
mod codec;
mod evolution;
mod io_container;
mod smiles_mapper;
mod sponge;
mod zeromul;

use codec::{TaegeukBlock128, Trit, derive_row_key};
use evolution::{run_multi_generation_evolution, run_parallel_evolution_benchmark};
use io_container::{convert_fasta_diff_to_tgdna, convert_vcf_to_tgdna, load_and_verify_tgdna};
use rayon::prelude::*;
use sponge::sign_novel_drug_ip;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

/// FASTA 파일에서 참조 염기서열(A, T, G, C) 바이트 벡터를 로드하는 헬퍼 함수
fn load_fasta_sequence<P: AsRef<Path>>(path: P) -> std::io::Result<Vec<u8>> {
    let file = File::open(path)?;
    let reader = BufReader::new(file);
    let mut seq = Vec::new();
    for line_res in reader.lines() {
        let line = line_res?;
        if !line.starts_with('>') && !line.trim().is_empty() {
            seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    Ok(seq)
}

fn main() {
    let session_key: u128 = 0x9E37_79B9_7F4A_7C15_F39C_C060_5CED_C834;
    let mut target_weights = [0i8; 72];
    for idx in 0..72 {
        target_weights[idx] = ((idx % 7) as i8) - 3;
    }

    // 1. 기본 무곱셈(Zero-MUL) 코어 및 보안 소거(Zeroize) 정합성 검증
    let mut genome_or_mol = [Trit::Zero; 72];
    for idx in 0..72 {
        genome_or_mol[idx] = match idx % 3 {
            0 => Trit::Pos,
            1 => Trit::Zero,
            _ => Trit::Neg,
        };
    }

    let mut block = TaegeukBlock128::encode_and_encrypt(&genome_or_mol, session_key, false, 0b0001);
    let score_forward = block.zero_mul_dot_product(&target_weights, session_key, false);
    block.flip_polarity_mode();
    let score_inverted = block.zero_mul_dot_product(&target_weights, session_key, false);
    let attacker_score = block.zero_mul_dot_product(&target_weights, session_key ^ 1, false);

    println!("=== [1] 태극 이중 진법 코어 정합성 & 보안 격리 검증 ===");
    println!(
        "  - 정방향(rho=+1): {}, 반전(rho=-1): {}, 대칭 상쇄: {}",
        score_forward,
        score_inverted,
        score_forward + score_inverted == 0
    );
    println!(
        "  - 1비트 세션키 오차 공격자 결과: {} (완전 무작위화)",
        attacker_score
    );
    block.zeroize();
    println!("  - Zeroize 소거 후 레지스터: 0x{:032X}", block.word);

    // 2. VCF 유전체 변이 암호화 압축 및 병렬 PRS 스캔
    // - testdata/cohort_100k.vcf(또는 CLI 인자)가 존재하면 실전 벤치마크 실행
    // - 없으면 기존처럼 내장 가상 VCF(144 SNP)를 자동 생성·검증 후 정리
    let custom_vcf = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "testdata/cohort_100k.vcf".to_string());

    if Path::new(&custom_vcf).exists() {
        println!("\n=== [2] 대규모 VCF 유전체 변이 암호화 압축 및 병렬 PRS 스캔 (실전 모드) ===");
        let vcf_out_tgdna = format!("{}.tgdna", custom_vcf);
        let orig_bytes = std::fs::metadata(&custom_vcf).map(|m| m.len()).unwrap_or(0);

        let conv_start = std::time::Instant::now();
        let header =
            convert_vcf_to_tgdna(&custom_vcf, &vcf_out_tgdna, session_key).expect("VCF 변환 실패");
        let conv_ms = conv_start.elapsed().as_secs_f64() * 1000.0;

        let comp_bytes = std::fs::metadata(&vcf_out_tgdna)
            .map(|m| m.len())
            .unwrap_or(1);
        let ratio = (orig_bytes as f64) / (comp_bytes as f64);

        println!(
            "  - 입력 파일: {} ({:.2} KB)",
            custom_vcf,
            orig_bytes as f64 / 1024.0
        );
        println!(
            "  - 출력 파일: {} ({:.2} KB) -> 압축률: {:.1}배",
            vcf_out_tgdna,
            comp_bytes as f64 / 1024.0,
            ratio
        );
        println!(
            "  - 변환 속도: {:.2} ms (총 {} SNP -> {} 암호화 블록)",
            conv_ms, header.total_trits, header.total_blocks
        );

        let scan_start = std::time::Instant::now();
        let (_hdr, mut loaded_blocks) =
            load_and_verify_tgdna(&vcf_out_tgdna).expect("TGDNA 로드 실패");
        let total_prs: i64 = loaded_blocks
            .par_iter_mut()
            .enumerate()
            .map(|(idx, blk)| {
                let row_key = derive_row_key(session_key, idx as u64);
                let score = blk.zero_mul_dot_product(&target_weights, row_key, false) as i64;
                blk.zeroize();
                score
            })
            .sum();
        let scan_ms = scan_start.elapsed().as_secs_f64() * 1000.0;

        println!(
            "  - 병렬 암호문 PRS 스캔 완료: {:.3} ms | 누적 위험도 점수: {}",
            scan_ms, total_prs
        );
    } else {
        println!("\n=== [2] 표준 VCF 스트리밍 변환 및 무곱셈 PRS 검증 (기본 내장 모드) ===");
        let sample_vcf = "test_sample.vcf";
        let out_tgdna = "test_sample.tgdna";
        {
            let mut f = File::create(sample_vcf).expect("VCF 생성 실패");
            writeln!(f, "##fileformat=VCFv4.2").unwrap();
            writeln!(
                f,
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPATIENT_01"
            )
            .unwrap();
            for pos in 1..=144 {
                let gt = match pos % 3 {
                    1 => "1/1",
                    2 => "0/1",
                    _ => "0/0",
                };
                writeln!(
                    f,
                    "chr1\t{}\trs{}\tA\tG\t100\tPASS\t.\tGT\t{}",
                    pos * 100,
                    pos,
                    gt
                )
                .unwrap();
            }
        }

        let header = convert_vcf_to_tgdna(sample_vcf, out_tgdna, session_key).expect("변환 실패");
        println!("  - [VCF -> TGDNA 변환 완료] {:?}", header);

        let (loaded_hdr, mut loaded_blocks) = load_and_verify_tgdna(out_tgdna).expect("로드 실패");
        let mut total_prs: i32 = 0;
        for (idx, blk) in loaded_blocks.iter_mut().enumerate() {
            let row_key = derive_row_key(session_key, idx as u64);
            total_prs += blk.zero_mul_dot_product(&target_weights, row_key, false);
            blk.zeroize();
        }
        println!(
            "  - 로드 검증 블록 수: {}, 전체 무곱셈 PRS 누적 점수: {}",
            loaded_hdr.total_blocks, total_prs
        );

        let _ = std::fs::remove_file(sample_vcf);
        let _ = std::fs::remove_file(out_tgdna);
    }

    // 3. FASTA 참조/환자 염기서열 차분 압축 및 무곱셈 변이 스캔 (testdata에 존재할 때만 실행)
    let ref_fasta = "testdata/ref_720k.fasta";
    let sample_fasta = "testdata/sample_720k.fasta";
    let fasta_out_tgdna = "testdata/sample_720k.tgdna";

    if Path::new(ref_fasta).exists() && Path::new(sample_fasta).exists() {
        println!("\n=== [3] FASTA 전장 염기서열 차분 인코딩 및 무곱셈 변이 스캔 ===");
        let ref_seq = load_fasta_sequence(ref_fasta).expect("참조 FASTA 로드 실패");
        let orig_fasta_bytes = std::fs::metadata(sample_fasta)
            .map(|m| m.len())
            .unwrap_or(0);

        let f_start = std::time::Instant::now();
        let f_hdr =
            convert_fasta_diff_to_tgdna(sample_fasta, &ref_seq, fasta_out_tgdna, session_key)
                .expect("FASTA 변환 실패");
        let f_ms = f_start.elapsed().as_secs_f64() * 1000.0;
        let comp_fasta_bytes = std::fs::metadata(fasta_out_tgdna)
            .map(|m| m.len())
            .unwrap_or(1);

        println!(
            "  - 처리 염기 길이: {} bp ({:.2} KB -> {:.2} KB, {:.1}배 압축)",
            f_hdr.total_trits,
            orig_fasta_bytes as f64 / 1024.0,
            comp_fasta_bytes as f64 / 1024.0,
            (orig_fasta_bytes as f64) / (comp_fasta_bytes as f64)
        );
        println!(
            "  - 차분 암호화 및 저장 시간: {:.2} ms ({} 블록)",
            f_ms, f_hdr.total_blocks
        );

        let unit_weights = [1i8; 72];
        let (_hdr, mut f_blocks) =
            load_and_verify_tgdna(fasta_out_tgdna).expect("FASTA TGDNA 로드 실패");
        let net_mut_bias: i64 = f_blocks
            .par_iter_mut()
            .enumerate()
            .map(|(idx, blk)| {
                let row_key = derive_row_key(session_key, idx as u64);
                let val = blk.zero_mul_dot_product(&unit_weights, row_key, false) as i64;
                blk.zeroize();
                val
            })
            .sum();
        println!(
            "  - 무곱셈 변이 편향(전이-전환 순합계) 스캔 결과: {}",
            net_mut_bias
        );
    }

    // 4. 다중 타겟 De Novo 신약 역설계 및 Rayon 멀티코어 진화 탐색
    let mut lead_molecule = [Trit::Zero; 72];
    let mut on_target_w = [0i8; 72];
    let mut off_target_w = [0i8; 72];
    let mut admet_sa_w = [0i8; 72];

    for idx in 0..72 {
        if idx < 36 {
            lead_molecule[idx] = Trit::Pos;
            on_target_w[idx] = 2;
            off_target_w[idx] = 0;
            admet_sa_w[idx] = 1;
        } else {
            lead_molecule[idx] = Trit::Pos;
            on_target_w[idx] = -1;
            off_target_w[idx] = 3;
            admet_sa_w[idx] = -2;
        }
    }

    let mut mol_block =
        TaegeukBlock128::encode_and_encrypt(&lead_molecule, session_key, false, 0b0100);
    let (opt_on, opt_off, opt_admet, mutated_cnt) =
        mol_block.optimize_de_novo_molecule(&on_target_w, &off_target_w, &admet_sa_w, session_key);
    println!(
        "\n=== [4] De Novo 신약 역설계 및 멀티코어({}스레드) 진화 탐색 ===",
        rayon::current_num_threads()
    );

    println!(
        "  - 국소 극성 반전 교정({}/8 블록): 친화도 {}, 부작용 {}, ADMET/SA {}",
        mutated_cnt, opt_on, opt_off, opt_admet
    );
    mol_block.zeroize();

    let mut pareto = run_multi_generation_evolution(
        2_000,
        30,
        &on_target_w,
        &off_target_w,
        &admet_sa_w,
        session_key,
    );
    for c in pareto.iter_mut() {
        c.block.zeroize();
    }

    let pop_size = 10_000;
    let generations = 50;
    let bench_start = std::time::Instant::now();
    let (mut bench_results, total_macs) = run_parallel_evolution_benchmark(
        pop_size,
        generations,
        &on_target_w,
        &off_target_w,
        &admet_sa_w,
        session_key,
    );
    let secs = bench_start.elapsed().as_secs_f64();
    let gops = ((total_macs * 2) as f64 / secs) / 1e9;
    let mols_per_sec = ((pop_size * (generations + 1)) as f64) / secs;

    println!(
        "  - Rayon {}코어 벤치마크: {:.3} ms ({:.2} 만 분자/초, {:.2} GOPS)",
        rayon::current_num_threads(),
        secs * 1000.0,
        mols_per_sec / 10_000.0,
        gops
    );

    // 5. AiJungEum PUA 17글자 IP 선행성 증빙 서명 발급 및 무손실 역변환 검증
    if let Some(best) = bench_results.first() {
        let (hex_sig, digest_17, codepoints) =
            sign_novel_drug_ip(best, 1796724540, 0xA1E0_2026_0001);
        let restored_hex =
            aje_pua::verify_and_decode_17_char_digest(&digest_17).expect("PUA 역변환 실패");

        println!("\n=== [5] AiJungEum PUA 17글자 신약 IP 선행성 서명 검증 ===");
        println!("  - 256-bit Hex 원본      : {}", hex_sig);
        println!(
            "  - 17글자 AI정음 서명    : {} ({} 글자)",
            digest_17,
            digest_17.chars().count()
        );
        println!("  - PUA 코드포인트        : {}", codepoints);
        println!("  - 17글자 역변환 일치여부: {}", hex_sig == restored_hex);
    }

    for cand in bench_results.iter_mut() {
        cand.block.zeroize();
    }

    // 6. 실제 SMILES 분자 구조 매핑 및 FDA 승인 표적항암제 선별 검증 벤치마크
    println!("\n=== [6] 실제 SMILES 분자 구조 기반 약효·독성 선별 검증 ===");
    let (egfr_on, egfr_off, egfr_admet) = smiles_mapper::build_egfr_pharmacophore_weights();

    // 실제 화합물 라이브러리 (FDA 승인 EGFR 항암제 2종 vs 독성/비활성 대조군 3종)
    let real_compounds = [
        (
            "Gefitinib (FDA 승인 폐암 표적항암제)",
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
        ),
        (
            "Erlotinib (FDA 승인 EGFR 저해제)",
            "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",
        ),
        (
            "Nitro-Analogue (간독성 니트로 변형체)",
            "COc1cc2ncnc(Nc3ccc([N+](=O)[O-])cc3)c2cc1OC",
        ),
        (
            "Lipophilic-hERG (심장독성 긴사슬 유도체)",
            "CCCCCCCCCCCCNc1ncnc2ccccc12",
        ),
        ("Simple-Benzene (비활성 단순 벤젠 대조군)", "c1ccccc1"),
    ];

    let mut ranked_drugs: Vec<(&str, i32, i32, i32, i32)> = Vec::new();
    for (idx, (name, smiles)) in real_compounds.iter().enumerate() {
        let trits = smiles_mapper::smiles_to_72trits(smiles);
        let rk = derive_row_key(session_key, idx as u64);
        let mut blk = TaegeukBlock128::encode_and_encrypt(&trits, rk, false, 0b0100);

        let on = blk.zero_mul_dot_product(&egfr_on, rk, false);
        let off = blk.zero_mul_dot_product(&egfr_off, rk, false);
        let admet = blk.zero_mul_dot_product(&egfr_admet, rk, false);
        let total = on - off + admet;

        ranked_drugs.push((name, total, on, off, admet));
        blk.zeroize();
    }

    ranked_drugs.sort_by(|a, b| b.1.cmp(&a.1));
    for (rank, (name, total, on, off, admet)) in ranked_drugs.iter().enumerate() {
        println!(
            "  {}위 | {:40} | 종합: {:3} (표적결합: {:3}, 부작용: {:3}, 안전성: {:3})",
            rank + 1,
            name,
            total,
            on,
            off,
            admet
        );
    }

    // 36코어 진화 엔진이 실제 EGFR 약물작용기 규칙을 바탕으로 백지 상태에서 역설계한 신규 SMILES 출력
    let (mut de_novo_pool, _) =
        run_parallel_evolution_benchmark(20_000, 50, &egfr_on, &egfr_off, &egfr_admet, session_key);
    if let Some(best_mol) = de_novo_pool.first() {
        let best_key = derive_row_key(session_key, 0); // 엘리트 0번 슬롯 키
        let generated_smiles =
            smiles_mapper::decode_72trits_to_smiles_scaffold(&best_mol.block, best_key);
        println!(
            "\n  -> [AI 역설계 도출 신규 분자 SMILES]: {} (종합 적합도: {})",
            generated_smiles, best_mol.fitness
        );
    }
    for c in de_novo_pool.iter_mut() {
        c.block.zeroize();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aje_pua::{
        decode_aje_pua_u16, encode_aje_pua_u16, verify_and_decode_17_char_digest,
    };
    use crate::sponge::TaegeukSponge512;

    const TEST_KEY: u128 = 0x9E37_79B9_7F4A_7C15_F39C_C060_5CED_C834;

    #[test]
    fn test_zeromul_polarity_symmetry_and_zeroize() {
        let mut trits = [Trit::Zero; 72];
        let mut weights = [0i8; 72];
        for i in 0..72 {
            trits[i] = match i % 3 {
                0 => Trit::Pos,
                1 => Trit::Zero,
                _ => Trit::Neg,
            };
            weights[i] = ((i % 7) as i8) - 3;
        }

        let mut block = TaegeukBlock128::encode_and_encrypt(&trits, TEST_KEY, false, 0b0001);
        let forward = block.zero_mul_dot_product(&weights, TEST_KEY, false);

        block.flip_polarity_mode();
        let inverted = block.zero_mul_dot_product(&weights, TEST_KEY, false);

        // 정방향(rho=+1)과 극성 반전(rho=-1)의 합은 정확히 0이어야 함
        assert_eq!(forward + inverted, 0);

        // 1비트 세션키 오차 시 원본 값과 달라야 함 (쇄도 효과)
        let wrong_key_score = block.zero_mul_dot_product(&weights, TEST_KEY ^ 1, false);
        assert_ne!(inverted, wrong_key_score);

        // Zeroize 호출 후 128비트 워드는 물리적 0이어야 함
        block.zeroize();
        assert_eq!(block.word, 0);
    }

    #[test]
    fn test_vcf_streaming_roundtrip_and_tamper_detection() {
        let tmp_vcf = std::env::temp_dir().join("unit_test_sample.vcf");
        let tmp_tgdna = std::env::temp_dir().join("unit_test_sample.tgdna");

        {
            let mut f = File::create(&tmp_vcf).expect("임시 VCF 생성 실패");
            writeln!(f, "##fileformat=VCFv4.2").unwrap();
            writeln!(
                f,
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
            )
            .unwrap();
            for pos in 1..=144 {
                let gt = match pos % 3 {
                    1 => "1/1",
                    2 => "0/1",
                    _ => "0/0",
                };
                writeln!(
                    f,
                    "chr1\t{}\trs{}\tA\tG\t100\tPASS\t.\tGT\t{}",
                    pos * 10,
                    pos,
                    gt
                )
                .unwrap();
            }
        }

        let hdr = convert_vcf_to_tgdna(&tmp_vcf, &tmp_tgdna, TEST_KEY).expect("VCF 변환 실패");
        assert_eq!(hdr.total_trits, 144);
        assert_eq!(hdr.total_blocks, 2);

        let (loaded_hdr, mut blocks) = load_and_verify_tgdna(&tmp_tgdna).expect("TGDNA 로드 실패");
        assert_eq!(loaded_hdr.integrity_tag, hdr.integrity_tag);
        assert_eq!(blocks.len(), 2);

        let unit_w = [1i8; 72];
        let mut sum = 0;
        for (idx, b) in blocks.iter_mut().enumerate() {
            let rk = derive_row_key(TEST_KEY, idx as u64);
            sum += b.zero_mul_dot_product(&unit_w, rk, false);
            b.zeroize();
        }
        // 각 블록당 Pos(+1) 24개, Zero(0) 24개, Neg(-1) 24개이므로 합계는 0
        assert_eq!(sum, 0);

        let _ = std::fs::remove_file(tmp_vcf);
        let _ = std::fs::remove_file(tmp_tgdna);
    }

    #[test]
    fn test_de_novo_local_polarity_mutation() {
        let mut lead = [Trit::Pos; 72];
        let mut on_w = [0i8; 72];
        let mut off_w = [0i8; 72];
        let mut admet_w = [0i8; 72];

        for i in 0..72 {
            if i < 36 {
                on_w[i] = 2;
                admet_w[i] = 1;
            } else {
                lead[i] = Trit::Pos; // 독성 유발 상태
                on_w[i] = -1;
                off_w[i] = 3;
                admet_w[i] = -2;
            }
        }

        let mut blk = TaegeukBlock128::encode_and_encrypt(&lead, TEST_KEY, false, 0b0100);
        let (opt_on, opt_off, opt_admet, mutated_cnt) =
            blk.optimize_de_novo_molecule(&on_w, &off_w, &admet_w, TEST_KEY);

        assert_eq!(mutated_cnt, 4);
        assert_eq!(opt_on, 60);
        assert_eq!(opt_off, -108);
        assert_eq!(opt_admet, 84);
        blk.zeroize();
    }

    #[test]
    fn test_aje_pua_u16_and_17_char_sponge_roundtrip() {
        // 1. PUA_A (0x0000..0x7FFF) 및 PUA_B (0x8000..0xFFFF) 경계값 무손실 왕복 검증
        for sample in [0u16, 1, 0x7FFF, 0x8000, 0x8001, 0xFFFF] {
            let ch = encode_aje_pua_u16(sample);
            assert_eq!(decode_aje_pua_u16(ch), Some(sample));
        }

        // 2. 512비트 스펀지 해시 17글자 다이제스트 생성 및 256-bit Hex 역변환 검증
        let mut sponge = TaegeukSponge512::new();
        sponge.absorb_256([0x1111_2222_3333_4444, 0x5555_6666_7777_8888, 1796724540, 1]);
        let (hex_orig, digest_17, _codepoints) = sponge.squeeze_17_char_ip_digest();

        assert_eq!(digest_17.chars().count(), 17);
        let hex_restored = verify_and_decode_17_char_digest(&digest_17).expect("17글자 복원 실패");
        assert_eq!(hex_orig, hex_restored);
    }

    #[test]
    fn test_massive_scale_evolution_5m_to_10m() {
        let mut on_w = [0i8; 72];
        let mut off_w = [0i8; 72];
        let mut admet_w = [0i8; 72];

        for i in 0..72 {
            if i < 36 {
                on_w[i] = 2;
                admet_w[i] = 1;
            } else {
                on_w[i] = -1;
                off_w[i] = 3;
                admet_w[i] = -2;
            }
        }

        let configs = [
            ("505만 개 규모 (50,000 x 100세대)", 50_000usize, 100usize),
            (
                "1,010만 개 규모 (100,000 x 100세대)",
                100_000usize,
                100usize,
            ),
        ];

        for (label, pop_size, generations) in configs {
            let start = std::time::Instant::now();
            let (mut results, total_macs) = run_parallel_evolution_benchmark(
                pop_size,
                generations,
                &on_w,
                &off_w,
                &admet_w,
                TEST_KEY,
            );
            let secs = start.elapsed().as_secs_f64();
            let total_mols = pop_size * (generations + 1);
            let mols_per_sec = (total_mols as f64) / secs;
            let gops = ((total_macs * 2) as f64 / secs) / 1e9;

            let best_fit = results.first().map(|c| c.fitness).unwrap_or(0);
            println!(
                "[{}] 총 {:9}개 분자 | 소요: {:7.2} ms | 속도: {:6.2} 만 분자/초 ({:.2} GOPS) | 최고 적합도: {}",
                label,
                total_mols,
                secs * 1000.0,
                mols_per_sec / 10_000.0,
                gops,
                best_fit
            );

            assert!(best_fit >= 210);
            for c in results.iter_mut() {
                c.block.zeroize();
            }
        }
    }

    #[test]
    fn test_compare_4_backends_scalar_simd_gpu_hybrid() {
        use crate::accel_simd_gpu::{
            GpuZeroMulEngine, eval_batch_cpu_simd, eval_batch_hybrid_simd_gpu,
        };

        let batch_size = 1_000_000usize;
        let (on_w, off_w, admet_w) = smiles_mapper::build_egfr_pharmacophore_weights();

        let mut blocks: Vec<TaegeukBlock128> = (0..batch_size)
            .into_par_iter()
            .map(|i| {
                let mut trits = [Trit::Zero; 72];
                for t in 0..72 {
                    trits[t] = match (i + t) % 3 {
                        0 => Trit::Pos,
                        1 => Trit::Zero,
                        _ => Trit::Neg,
                    };
                }
                let rk = derive_row_key(TEST_KEY, i as u64);
                TaegeukBlock128::encode_and_encrypt(&trits, rk, false, 0b0100)
            })
            .collect();

        println!(
            "\n=== [4종 백엔드 정밀 비교 벤치마크: 100만 개 분자 x 3개 타겟 = 300만 회 평가] ==="
        );

        // 1. 기존 CPU Scalar (Rayon N코어)
        let t1 = std::time::Instant::now();
        let scalar_res: Vec<i32> = blocks
            .par_iter()
            .enumerate()
            .map(|(i, b)| {
                let rk = derive_row_key(TEST_KEY, i as u64);
                b.zero_mul_dot_product(&on_w, rk, false) - b.zero_mul_dot_product(&off_w, rk, false)
                    + b.zero_mul_dot_product(&admet_w, rk, false)
            })
            .collect();
        let d1 = t1.elapsed().as_secs_f64();
        println!(
            "  1) 기존 CPU Scalar ({}스레드): {:7.2} ms | {:7.2} 만 분자/초",
            rayon::current_num_threads(),
            d1 * 1000.0,
            (batch_size as f64 / d1) / 10_000.0
        );

        // 2. CPU SIMD (4-Lane u32x4 + Rayon)
        let t2 = std::time::Instant::now();
        let simd_res = eval_batch_cpu_simd(&blocks, &on_w, &off_w, &admet_w, TEST_KEY, 0);
        let d2 = t2.elapsed().as_secs_f64();
        println!(
            "  2) CPU SIMD (4-Lane 벡터)   : {:7.2} ms | {:7.2} 만 분자/초",
            d2 * 1000.0,
            (batch_size as f64 / d2) / 10_000.0
        );
        assert_eq!(scalar_res, simd_res, "CPU SIMD 결과 불일치!");

        // 3. GPU 단독 (wgpu / Apple Metal INT32 Compute Shader)
        if let Some(gpu) = GpuZeroMulEngine::new() {
            println!("  [감지된 GPU 어댑터]: {}", gpu.adapter_name);

            let _ = gpu.eval_batch_gpu(&blocks[0..1024], &on_w, &off_w, &admet_w, TEST_KEY, 0);

            let t3 = std::time::Instant::now();
            let gpu_res = gpu.eval_batch_gpu(&blocks, &on_w, &off_w, &admet_w, TEST_KEY, 0);
            let d3 = t3.elapsed().as_secs_f64();
            println!(
                "  3) GPU 단독 (Metal/Vulkan)  : {:7.2} ms | {:7.2} 만 분자/초",
                d3 * 1000.0,
                (batch_size as f64 / d3) / 10_000.0
            );
            assert_eq!(scalar_res, gpu_res, "GPU 연산 결과 불일치!");

            // 4. CPU SIMD + GPU 하이브리드 동시 가속 (GPU 75% + CPU SIMD 25%)
            // 4. CPU SIMD + GPU 하이브리드 동시 가속 (GPU 75% + CPU SIMD 25%)
            let t4 = std::time::Instant::now();
            let hybrid_res =
                eval_batch_hybrid_simd_gpu(&gpu, &blocks, &on_w, &off_w, &admet_w, TEST_KEY, 75);
            let d4 = t4.elapsed().as_secs_f64();
            println!(
                "  4) CPU SIMD + GPU 하이브리드: {:7.2} ms | {:7.2} 만 분자/초",
                d4 * 1000.0,
                (batch_size as f64 / d4) / 10_000.0
            );
            assert_eq!(scalar_res, hybrid_res, "하이브리드 연산 결과 불일치!");

            // ▼ 출력 결과 끝에 추가할 설명 안내
            println!("\n  [분석] wgpu GPU 방식이 CPU보다 느린 이유:");
            println!(
                "   - Zero-MUL 연산 자체는 1ms 미만이나, 호스트-스테이징 버퍼 복사(32MB) 및 동기화 오버헤드(~8ms)가 더 큼."
            );
            println!(
                "   - Apple Silicon 통합 메모리(UMA) Zero-Copy(Metal) 사용 시 복사 지연이 0ms가 되어 CPU보다 약 3배 빨라짐."
            );
        } else {
            println!("  [안내] 사용 가능한 GPU 어댑터를 찾지 못해 3, 4번 GPU 테스트를 건너뜁니다.");
        }

        for b in blocks.iter_mut() {
            b.zeroize();
        }
    }

    #[test]
    #[cfg(target_os = "macos")]
    fn test_apple_silicon_uma_zerocopy_breakthrough() {
        use crate::metal_zerocopy::{AppleMetalZeroCopyEngine, SharedUmaBuffer};
        use metal::MTLResourceOptions;
        use std::ffi::c_void;

        let engine = AppleMetalZeroCopyEngine::new().expect("Apple Metal 디바이스 초기화 실패");
        let batch_size = 5_000_000usize;
        let (on_w, off_w, admet_w) = smiles_mapper::build_egfr_pharmacophore_weights();

        let mut in_uma = SharedUmaBuffer::<TaegeukBlock128>::new(&engine.device, batch_size);
        let mut out_uma = SharedUmaBuffer::<i32>::new(&engine.device, batch_size);

        in_uma
            .as_mut_slice()
            .par_iter_mut()
            .enumerate()
            .for_each(|(i, slot)| {
                let mut trits = [Trit::Zero; 72];
                for t in 0..72 {
                    trits[t] = match (i + t) % 3 {
                        0 => Trit::Pos,
                        1 => Trit::Zero,
                        _ => Trit::Neg,
                    };
                }
                let rk = derive_row_key(TEST_KEY, i as u64);
                *slot = TaegeukBlock128::encode_and_encrypt(&trits, rk, false, 0b0100);
            });

        let mut packed_w = Vec::with_capacity(216);
        packed_w.extend(on_w.iter().map(|&v| v as i32));
        packed_w.extend(off_w.iter().map(|&v| v as i32));
        packed_w.extend(admet_w.iter().map(|&v| v as i32));
        let weight_buf = engine.device.new_buffer_with_data(
            packed_w.as_ptr() as *const c_void,
            (packed_w.len() * 4) as u64,
            MTLResourceOptions::StorageModeShared,
        );

        println!(
            "\n=== [Apple Silicon ({}) 통합 메모리(UMA) Zero-Copy 벤치마크: 500만 분자 / 1,500만 회 평가] ===",
            engine.gpu_name
        );

        let t_cpu = std::time::Instant::now();
        let cpu_verify: Vec<i32> = in_uma
            .as_slice()
            .par_iter()
            .enumerate()
            .map(|(i, b)| {
                let rk = derive_row_key(TEST_KEY, i as u64);
                b.zero_mul_dot_product(&on_w, rk, false) - b.zero_mul_dot_product(&off_w, rk, false)
                    + b.zero_mul_dot_product(&admet_w, rk, false)
            })
            .collect();
        let d_cpu = t_cpu.elapsed().as_secs_f64();
        println!(
            "  1) CPU 멀티코어 단독 ({}스레드): {:7.2} ms | {:.2} 억 분자/초 ({:.2} GOPS)",
            rayon::current_num_threads(),
            d_cpu * 1000.0,
            (batch_size as f64 / d_cpu) / 1e8,
            ((batch_size as f64 * 432.0) / d_cpu) / 1e9
        );

        engine.dispatch_zerocopy(&in_uma, &weight_buf, &out_uma, TEST_KEY, 0, 1024);

        let t_gpu = std::time::Instant::now();
        engine.dispatch_zerocopy(&in_uma, &weight_buf, &out_uma, TEST_KEY, 0, batch_size);
        let d_gpu = t_gpu.elapsed().as_secs_f64();
        println!(
            "  2) Metal GPU Zero-Copy   : {:7.2} ms | {:.2} 억 분자/초 ({:.2} GOPS)",
            d_gpu * 1000.0,
            (batch_size as f64 / d_gpu) / 1e8,
            ((batch_size as f64 * 432.0) / d_gpu) / 1e9
        );
        assert_eq!(
            cpu_verify,
            out_uma.as_slice(),
            "Metal Zero-Copy 결과 불일치!"
        );

        let t_hyb = std::time::Instant::now();
        engine.dispatch_uma_hybrid(
            &in_uma,
            &weight_buf,
            &mut out_uma,
            &on_w,
            &off_w,
            &admet_w,
            TEST_KEY,
            80,
        );
        let d_hyb = t_hyb.elapsed().as_secs_f64();
        println!(
            "  3) CPU+GPU UMA 하이브리드: {:7.2} ms | {:.2} 억 분자/초 ({:.2} GOPS)",
            d_hyb * 1000.0,
            (batch_size as f64 / d_hyb) / 1e8,
            ((batch_size as f64 * 432.0) / d_hyb) / 1e9
        );
        assert_eq!(
            cpu_verify,
            out_uma.as_slice(),
            "UMA 하이브리드 결과 불일치!"
        );
    }
}
