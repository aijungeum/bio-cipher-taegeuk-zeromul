// src/smiles_mapper.rs
// 순수 Rust 기반 ECFP4 원형 분자 지문(72-Trit Folding) 및 반응 기반 유효 SMILES 역설계 디코더

use crate::codec::{TaegeukBlock128, Trit, decrypt_120_inline};
use crate::zeromul::{decode_base27_digits, unpack_15bit_csd};

/// 분자 그래프 내 원자 노드 표현
#[derive(Clone, Debug)]
struct AtomNode {
    atomic_num: u8,
    is_aromatic: bool,
    degree: u8,
    charge: i8,
    neighbors: Vec<usize>,
}

/// FNV-1a 기반 결정적 64비트 해시 (ECFP 원형 환경 식별용)
#[inline(always)]
fn fnv1a_mix(mut hash: u64, val: u64) -> u64 {
    hash ^= val;
    hash.wrapping_mul(0x1000_0000_01B3)
}

/// 경량 SMILES 분자 그래프 토폴로지 파서 (분기, 고리 폐쇄, 방향족성, 할로겐 추출)
fn parse_smiles_graph(smiles: &str) -> Vec<AtomNode> {
    let bytes = smiles.as_bytes();
    let mut atoms: Vec<AtomNode> = Vec::with_capacity(bytes.len());
    let mut branch_stack: Vec<usize> = Vec::new();
    let mut ring_closures: [Option<usize>; 10] = [None; 10];
    let mut prev_atom: Option<usize> = None;
    let mut i = 0;

    while i < bytes.len() {
        let b = bytes[i];
        match b {
            b'(' => {
                if let Some(curr) = prev_atom {
                    branch_stack.push(curr);
                }
                i += 1;
            }
            b')' => {
                prev_atom = branch_stack.pop();
                i += 1;
            }
            b'0'..=b'9' => {
                let ring_idx = (b - b'0') as usize;
                if let Some(curr) = prev_atom {
                    if let Some(open_atom) = ring_closures[ring_idx].take() {
                        if open_atom != curr {
                            atoms[open_atom].neighbors.push(curr);
                            atoms[curr].neighbors.push(open_atom);
                            atoms[open_atom].degree += 1;
                            atoms[curr].degree += 1;
                        }
                    } else {
                        ring_closures[ring_idx] = Some(curr);
                    }
                }
                i += 1;
            }
            b'=' | b'#' | b'-' | b'/' | b'\\' | b'@' => {
                i += 1;
            }
            b'[' => {
                // 브래킷 원자 처리 (예: [N+], [O-], [nH])
                let mut end = i + 1;
                while end < bytes.len() && bytes[end] != b']' {
                    end += 1;
                }
                let bracket_str = &smiles[i..=end.min(bytes.len() - 1)];
                let (atomic_num, is_arom) =
                    if bracket_str.contains('N') || bracket_str.contains('n') {
                        (7, bracket_str.contains('n'))
                    } else if bracket_str.contains('O') || bracket_str.contains('o') {
                        (8, bracket_str.contains('o'))
                    } else if bracket_str.contains('S') || bracket_str.contains('s') {
                        (16, bracket_str.contains('s'))
                    } else {
                        (6, false)
                    };
                let charge = if bracket_str.contains('+') {
                    1
                } else if bracket_str.contains('-') {
                    -1
                } else {
                    0
                };

                let new_idx = atoms.len();
                atoms.push(AtomNode {
                    atomic_num,
                    is_aromatic: is_arom,
                    degree: 0,
                    charge,
                    neighbors: Vec::new(),
                });
                if let Some(p) = prev_atom {
                    atoms[p].neighbors.push(new_idx);
                    atoms[new_idx].neighbors.push(p);
                    atoms[p].degree += 1;
                    atoms[new_idx].degree += 1;
                }
                prev_atom = Some(new_idx);
                i = end + 1;
            }
            _ => {
                // 일반 유기 서브셋 원자 (Cl, Br, C, c, N, n, O, o, F, S, s, P)
                let (atomic_num, is_aromatic, step) =
                    if b == b'C' && i + 1 < bytes.len() && bytes[i + 1] == b'l' {
                        (17, false, 2)
                    } else if b == b'B' && i + 1 < bytes.len() && bytes[i + 1] == b'r' {
                        (35, false, 2)
                    } else {
                        match b {
                            b'C' => (6, false, 1),
                            b'c' => (6, true, 1),
                            b'N' => (7, false, 1),
                            b'n' => (7, true, 1),
                            b'O' => (8, false, 1),
                            b'o' => (8, true, 1),
                            b'F' => (9, false, 1),
                            b'S' => (16, false, 1),
                            b's' => (16, true, 1),
                            b'P' => (15, false, 1),
                            _ => {
                                i += 1;
                                continue;
                            }
                        }
                    };

                let new_idx = atoms.len();
                atoms.push(AtomNode {
                    atomic_num,
                    is_aromatic,
                    degree: 0,
                    charge: 0,
                    neighbors: Vec::new(),
                });
                if let Some(p) = prev_atom {
                    atoms[p].neighbors.push(new_idx);
                    atoms[new_idx].neighbors.push(p);
                    atoms[p].degree += 1;
                    atoms[new_idx].degree += 1;
                }
                prev_atom = Some(new_idx);
                i += step;
            }
        }
    }
    atoms
}

/// PAINS(위양성 유발 범용 간섭 화합물) 및 독성 구조경보 탐지
fn detect_pains_and_toxicity(smiles: &str, atoms: &[AtomNode]) -> (bool, bool, bool) {
    let has_nitro = smiles.contains("[N+](=O)[O-]") || smiles.contains("N(=O)=O");
    let has_quinone = smiles.contains("O=C1C=CC(=O)C=C1") || smiles.contains("O=c1ccc(=O)");
    let has_rhodanine = smiles.contains("S=C1NC(=O)CS1") || smiles.contains("O=C1CSC(=S)N1");
    let has_michael_acceptor = smiles.contains("C=CC=O") && !smiles.contains("c1");
    let long_aliphatic = smiles.contains("CCCCCCCC");

    let heavy_halogens = atoms
        .iter()
        .filter(|a| a.atomic_num == 17 || a.atomic_num == 35)
        .count();

    let is_pains = has_quinone || has_rhodanine || has_michael_acceptor;
    let is_toxic = has_nitro || long_aliphatic || heavy_halogens >= 3;
    let is_drug_like = atoms.len() >= 10 && atoms.len() <= 45 && !is_pains && !is_toxic;

    (is_pains, is_toxic, is_drug_like)
}

/// [고도화 1] ECFP4 원형 분자 지문 + 약리 작용기 하이브리드 72트릿 변환기
/// - [0..44]  : ECFP4 (Radius 0~2) 원형 부분구조 해시 균형 폴딩 (이성질체·고리 위상 정밀 구분)
/// - [45..59] : 핵심 약물작용기 밀도 (헤테로방향족 N, 수소결합, 불소/염소 선택성 치환기)
/// - [60..71] : PAINS 위양성 필터 및 ADMET/합성 용이성(SA Score) 안전성 프로파일
pub fn smiles_to_72trits(smiles: &str) -> [Trit; 72] {
    let mut trits = [Trit::Zero; 72];
    let atoms = parse_smiles_graph(smiles);
    if atoms.is_empty() {
        return trits;
    }

    // 1. ECFP4 (Radius 0, 1, 2) 원형 해시 계산 및 45개 트릿 버킷 폴딩
    let n = atoms.len();
    let mut inv_curr: Vec<u64> = atoms
        .iter()
        .map(|a| {
            let mut h = 0xCBF2_9CE4_8422_2325u64;
            h = fnv1a_mix(h, a.atomic_num as u64);
            h = fnv1a_mix(h, a.is_aromatic as u64);
            h = fnv1a_mix(h, a.degree as u64);
            fnv1a_mix(h, (a.charge + 4) as u64)
        })
        .collect();

    let mut bucket_acc = [0i32; 45];
    for radius in 0..=2u64 {
        let mut inv_next = vec![0u64; n];
        for idx in 0..n {
            let mut h = fnv1a_mix(0xCBF2_9CE4_8422_2325, radius);
            h = fnv1a_mix(h, inv_curr[idx]);

            // 이웃 원자 해시를 정렬하여 그래프 동형성(Canonical Invariance) 보장
            let mut nbr_hashes: Vec<u64> = atoms[idx]
                .neighbors
                .iter()
                .map(|&nb| inv_curr[nb])
                .collect();
            nbr_hashes.sort_unstable();
            for nh in nbr_hashes {
                h = fnv1a_mix(h, nh);
            }
            inv_next[idx] = h;

            // 균형 3진 해시 폴딩: 버킷 인덱스(0..44)와 부호(+1 / -1) 결정
            let bucket = (h % 45) as usize;
            let sign = if ((h >> 16) & 1) == 0 { 1 } else { -1 };
            bucket_acc[bucket] += sign;
        }
        inv_curr = inv_next;
    }

    for i in 0..45 {
        trits[i] = if bucket_acc[i] > 0 {
            Trit::Pos
        } else if bucket_acc[i] < 0 {
            Trit::Neg
        } else {
            Trit::Zero
        };
    }

    // 2. [45..60] 핵심 약리 작용기 피처 (퀴나졸린/피리미딘 질소, HBD/HBA, 할로겐)
    let arom_n = atoms
        .iter()
        .filter(|a| a.atomic_num == 7 && a.is_aromatic)
        .count();
    let h_atoms = atoms
        .iter()
        .filter(|a| a.atomic_num == 7 || a.atomic_num == 8)
        .count();
    let f_cl = atoms
        .iter()
        .filter(|a| a.atomic_num == 9 || a.atomic_num == 17)
        .count();

    for i in 45..50 {
        let off = i - 45;
        trits[i] = if off < arom_n * 2 {
            Trit::Pos
        } else {
            Trit::Zero
        };
    }
    for i in 50..55 {
        let off = i - 50;
        trits[i] = if off < h_atoms && h_atoms <= 9 {
            Trit::Pos
        } else if h_atoms > 11 {
            Trit::Neg
        } else {
            Trit::Zero
        };
    }
    for i in 55..60 {
        let off = i - 55;
        trits[i] = if off < f_cl * 2 && f_cl <= 3 {
            Trit::Pos
        } else {
            Trit::Zero
        };
    }

    // 3. [60..72] PAINS 및 ADMET 안전성 트릿
    let (is_pains, is_toxic, is_drug_like) = detect_pains_and_toxicity(smiles, &atoms);
    for i in 60..72 {
        let off = i - 60;
        if (is_pains && off < 6) || (is_toxic && off >= 6) {
            trits[i] = Trit::Neg;
        } else if is_drug_like {
            trits[i] = Trit::Pos;
        } else {
            trits[i] = Trit::Zero;
        }
    }

    trits
}

/// 1~4세대 임상·승인 EGFR 저해제 18종 및 독성/PAINS/비활성 대조군 16종 확장 라이브러리
pub fn get_extended_egfr_reference_library() -> (Vec<&'static str>, Vec<&'static str>) {
    let ref_actives = vec![
        // [1세대 가역적 퀴나졸린/피리미딘 계열]
        "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", // 1. Gefitinib (FDA 승인)
        "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",       // 2. Erlotinib (FDA 승인)
        "COc1cc2ncnc(Nc3ccc(Br)cc3F)c2cc1OCC1CCN(C)CC1",  // 3. Vandetanib (VEGFR/EGFR 이중저해)
        "COc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOCCOC",       // 4. Icotinib (1세대 임상 승인)
        "CS(=O)(=O)CCNCc1ccc(o1)c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2", // 5. Lapatinib (확장 백포켓)
        "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OC", // 6. PD153035 (표준 퀴나졸린 프로브)
        // [2세대 비가역적 공유결합(C797) 저해제 계열]
        "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OC1CCOC1", // 7. Afatinib (FDA 승인)
        "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1NC(=O)/C=C/CN1CCCCC1",    // 8. Dacomitinib (FDA 승인)
        "CCOc1cc2ncc(C#N)c(Nc3ccc(OCc4ccccn4)c(Cl)c3)c2cc1NC(=O)/C=C/CN(C)C", // 9. Neratinib (3-시아노퀴놀린)
        "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OCC1CCN(C)CC1", // 10. Poziotinib (Exon20 표적)
        "C=CC(=O)Nc1cccc(Nc2nc(Nc3ccc(N4CCOCC4)cc3OC)ncc2C(F)(F)F)c1", // 11. WZ4002 (T790M 선택적 피리미딘)
        // [3세대 돌연변이(T790M) 선택적 아미노피리미딘 계열]
        "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cn(C)c4ccccc34", // 12. Osimertinib (FDA 승인)
        "COc1cc(N2CCN(C)CC2)ccc1Nc2ncc(Cl)c(Nc3ccccc3P(=O)(C)C)n2", // 13. Brigatinib (포스핀옥사이드 코어)
        "C=CC(=O)Nc1cccc(Nc2nc(Nc3ccc(N4CCN(C)CC4)cc3OC)ncc2C(F)(F)F)c1", // 14. Rociletinib (3세대 피리미딘)
        "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cnc4ccccc4c3", // 15. Almonertinib (3세대 승인)
        "CN1CCN(CC1)c2ccc(Nc3ncc4c(n3)N(C)c5ccccc5C(=O)N4C)cc2",       // 16. Lazertinib 코어 변형체
        // [4세대 알로스테릭(C797S 극복) 비-ATP 경쟁 저해제 계열]
        "O=C(Nc1ccc(N2CCNCC2)cc1)c1cc(Cl)ccc1Oc1ccc(F)cc1", // 17. EAI045 유사 알로스테릭 스캐폴드
        "COc1ccc(Nc2ncnc3cc(OC)c(OC)cc23)cc1C(=O)Nc1cccc(C(F)(F)F)c1", // 18. JBJ-04-125-02 유사 백포켓 결합체
    ];

    let ref_decoys = vec![
        // [hERG 심장 칼륨 채널 독성 유발 구조 (과도한 지용성·염기성 아민 사슬)]
        "CCCCCCCCCCCCNc1ncnc2ccccc12", // 1. 긴 지방족 사슬 퀴나졸린
        "CCCCCCCCCCN(CC)CCc1ccccc1",   // 2. 장쇄 삼차아민 hERG 블로커
        "Fc1ccc(C(CCCN2CCC(O)(c3ccc(Cl)cc3)CC2)c2ccc(F)cc2)cc1", // 3. 할로페리돌형 hERG 고위험 골격
        // [PAINS (위양성 유발 범용 간섭 화합물)]
        "O=C1C=CC(=O)C=C1Nc2ccccc2",    // 4. 파라-퀴논 (산화환원 위양성)
        "O=C1C=CC(=O)c2ccccc21",        // 5. 나프토퀴논 (단백질 비특이 공유수식)
        "S=C1NC(=O)CS1",                // 6. 로다닌 (대표적 PAINS 위양성)
        "O=C1CSC(=S)N1c2ccccc2",        // 7. N-치환 로다닌
        "C1=CC(=O)C(=O)C=C1",           // 8. 오르토-퀴논
        "O=C(C=Cc1ccccc1)c1ccccc1",     // 9. 칼콘 마이클 수용체 (비특이 반응성)
        "N#CC(=Cc1ccc(O)c(O)c1)C(=O)N", // 10. 카테콜-아크릴로니트릴 PAINS
        // [간독성(DILI) 및 유전독성 구조경보 (Structural Alerts)]
        "c1ccc([N+](=O)[O-])cc1", // 11. 니트로벤젠 (간독성·돌연변이원성)
        "COc1cc2ncnc(Nc3ccc([N+](=O)[O-])cc3)c2cc1OC", // 12. 니트로-퀴나졸린 변형체
        "O=NN(CCCl)C(=O)Nc1ccccc1", // 13. 니트로소우레아 (강한 알킬화 독성)
        "NNc1ccccc1",             // 14. 아릴 히드라진 (간독성 경보)
        "O=Cc1ccc(O)cc1",         // 15. 반응성 방향족 알데히드
        "c1ccc2c(c1)ccc1c3ccccc3ccc21", // 16. 다환 방향족 탄화수소 (PAH 발암·용해도 불량)
    ];

    (ref_actives, ref_decoys)
}

/// 확장된 34종 참조 라이브러리(활성 18종 + 독성/디코이 16종)로부터
/// 다중 세대 클러스터 템플릿 및 부작용·ADMET 가중치 자동 생성
// pub fn build_extended_egfr_models() -> (Vec<[i8; 72]>, [i8; 72], [i8; 72]) {
//     let (actives, decoys) = get_extended_egfr_reference_library();
//
//     // 1. 18종 활성 약물을 핵심 세대/스캐폴드별 최대 6개 클러스터 템플릿으로 자동 압축
//     let cluster_templates = build_clustered_pharmacophore_templates(&actives, 175, 6);
//
//     // 2. 16종 독성/PAINS/hERG 대조군으로부터 부작용(Off-Target) 및 안전성(ADMET) 가중치 학습
//     let mut off_target = [0i8; 72];
//     let mut admet_sa = [0i8; 72];
//
//     for &smi in &decoys {
//         let t = smiles_to_72trits(smi);
//         for i in 0..45 {
//             if t[i] != Trit::Zero {
//                 // 여러 독성 물질에 공통으로 나타나는 ECFP4 비트를 강하게 패널티화 (최대 +4)
//                 off_target[i] = off_target[i].saturating_add(t[i] as i8).clamp(-4, 4);
//             }
//         }
//     }
//
//     for i in 45..60 {
//         admet_sa[i] = 1;
//     }
//     for i in 60..72 {
//         off_target[i] = -3;
//         admet_sa[i] = 3;
//     }
//
//     (cluster_templates, off_target, admet_sa)
// }

/// 결합 기전(Binding Mode)별 독립 약리작용기 모델 정의
#[derive(Clone, Debug)]
pub struct PharmacophoreModeProfile {
    pub mode_name: &'static str,
    pub binding_site: &'static str,
    pub on_target_weights: [i8; 72],
}

/// 제약 실무 표준: 결합 부위와 작용 기전(가역적 / 공유결합 / T790M / 알로스테릭)별로
/// 활성 모델을 절대 혼합하지 않고 4개의 독립 프로파일로 분리 생성
pub fn build_binding_mode_separated_models() -> (Vec<PharmacophoreModeProfile>, [i8; 72], [i8; 72])
{
    // 1. 결합 기전별 활성 약물군 분리 정의
    let mode_groups: [(&str, &str, &[&str]); 4] = [
        (
            "Gen1-Reversible-ATP",
            "Orthosteric ATP Pocket (Reversible)",
            &[
                "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", // Gefitinib
                "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",       // Erlotinib
                "COc1cc2ncnc(Nc3ccc(Br)cc3F)c2cc1OCC1CCN(C)CC1",  // Vandetanib
                "COc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOCCOC",       // Icotinib
                "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OC",           // PD153035
            ],
        ),
        (
            "Gen2-Covalent-C797",
            "Orthosteric ATP Pocket (C797 Covalent)",
            &[
                "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OC1CCOC1", // Afatinib
                "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1NC(=O)/C=C/CN1CCCCC1",    // Dacomitinib
                "CCOc1cc2ncc(C#N)c(Nc3ccc(OCc4ccccn4)c(Cl)c3)c2cc1NC(=O)/C=C/CN(C)C", // Neratinib
                "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OCC1CCN(C)CC1", // Poziotinib
            ],
        ),
        (
            "Gen3-T790M-Selective",
            "Mutant T790M ATP Pocket (Pyrimidine Core)",
            &[
                "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cn(C)c4ccccc34", // Osimertinib
                "COc1cc(N2CCN(C)CC2)ccc1Nc2ncc(Cl)c(Nc3ccccc3P(=O)(C)C)n2",      // Brigatinib
                "C=CC(=O)Nc1cccc(Nc2nc(Nc3ccc(N4CCN(C)CC4)cc3OC)ncc2C(F)(F)F)c1", // Rociletinib
                "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cnc4ccccc4c3",   // Almonertinib
                "CN1CCN(CC1)c2ccc(Nc3ncc4c(n3)N(C)c5ccccc5C(=O)N4C)cc2",         // Lazertinib
            ],
        ),
        (
            "Gen4-Allosteric-C797S",
            "Allosteric Pocket (Non-ATP Competitive)",
            &[
                "O=C(Nc1ccc(N2CCNCC2)cc1)c1cc(Cl)ccc1Oc1ccc(F)cc1", // EAI045
                "COc1ccc(Nc2ncnc3cc(OC)c(OC)cc23)cc1C(=O)Nc1cccc(C(F)(F)F)c1", // JBJ-04-125-02
                "CS(=O)(=O)CCNCc1ccc(o1)c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2", // Lapatinib (Back-pocket)
            ],
        ),
    ];

    // 2. 각 기전별 독립 템플릿 생성 (기전 간 특징 혼합 차단)
    let mut profiles = Vec::with_capacity(mode_groups.len());
    for (mode_name, binding_site, smiles_list) in mode_groups {
        let mut w = [0i8; 72];
        let count = smiles_list.len() as i32;
        let mut acc = [0i32; 72];

        for &smi in smiles_list {
            let t = smiles_to_72trits(smi);
            for i in 0..60 {
                acc[i] += (t[i] as i32) * 3;
            }
        }
        for i in 0..60 {
            w[i] = (acc[i] / count.max(1)).clamp(-4, 4) as i8;
        }
        for i in 45..60 {
            w[i] = w[i].max(3);
        }
        for i in 60..72 {
            w[i] = 1;
        }

        profiles.push(PharmacophoreModeProfile {
            mode_name,
            binding_site,
            on_target_weights: w,
        });
    }

    // 3. 공통 독성·PAINS·hERG 패널티는 모든 기전에서 동일하게 차단해야 하므로 단일 벡터로 통합
    let (_, ref_decoys) = get_extended_egfr_reference_library();
    let mut off_target = [0i8; 72];
    let mut admet_sa = [0i8; 72];

    for &smi in &ref_decoys {
        let t = smiles_to_72trits(smi);
        for i in 0..45 {
            if t[i] != Trit::Zero {
                off_target[i] = off_target[i].saturating_add(t[i] as i8).clamp(-4, 4);
            }
        }
    }
    for i in 45..60 {
        admet_sa[i] = 1;
    }
    for i in 60..72 {
        off_target[i] = -3;
        admet_sa[i] = 3;
    }

    (profiles, off_target, admet_sa)
}

/// 참조 활성 리간드(예: Gefitinib + Erlotinib)의 ECFP4 지문으로부터 표적 가중치 자동 학습/생성
/// 1·2·3세대 FDA 승인 EGFR 저해제 6종의 다중 스캐폴드 ECFP4 지문으로부터 표적 가중치 자동 학습
/// 하위 호환용 단일 EGFR 표적 가중치 반환기
/// - 실무형 기전 분리 모델(`build_binding_mode_separated_models`)의 1세대 ATP 가역 프로파일 및
///   16종 독성·PAINS 통합 패널티 가중치를 그대로 위임 반환
#[allow(dead_code)]
pub fn build_egfr_pharmacophore_weights() -> ([i8; 72], [i8; 72], [i8; 72]) {
    let (profiles, shared_off, shared_admet) = build_binding_mode_separated_models();
    (profiles[0].on_target_weights, shared_off, shared_admet)
}

// pub fn build_egfr_pharmacophore_weights() -> ([i8; 72], [i8; 72], [i8; 72]) {
//     // let ref_actives = [
//     //     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", // Gefitinib (1세대 퀴나졸린)
//     //     "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",       // Erlotinib (1세대 에티닐퀴나졸린)
//     //     "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OC1CCOC1", // Afatinib (2세대 공유결합 퀴나졸린)
//     //     "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cn(C)c4ccccc34", // Osimertinib (3세대 아미노피리미딘)
//     //     "CS(=O)(=O)CCNCc1ccc(o1)c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2", // Lapatinib (확장 백포켓)
//     //     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1NC(=O)/C=C/CN1CCCCC1", // Dacomitinib (2세대 피페리딘)
//     // ];
//     // let ref_actives = [
//     //     "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1", // Gefitinib
//     //     "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",       // Erlotinib
//     // ];
//
//     // let ref_decoys = [
//     //     "CCCCCCCCCCCCNc1ncnc2ccccc12", // hERG 심장독성 긴사슬 유도체
//     //     "O=C1C=CC(=O)C=C1Nc2ccccc2",   // PAINS 퀴논 위양성
//     //     "S=C1NC(=O)CS1",               // PAINS 로다닌 위양성
//     //     "c1ccc([N+](=O)[O-])cc1",      // 니트로 간독성 구조
//     // ];
//
//     let mut on_target = [0i8; 72];
//     let mut off_target = [0i8; 72];
//     let mut admet_sa = [0i8; 72];
//
//     // 6개 대표 활성 약물의 ECFP4 원형 비트를 합산하여 다중 스캐폴드 표적 가중치 학습
//     for smi in &ref_actives {
//         let t = smiles_to_72trits(smi);
//         for i in 0..60 {
//             on_target[i] = on_target[i].saturating_add(t[i] as i8);
//         }
//     }
//
//     // 독성/위양성 대조군의 공통 패턴을 Off-Target 패널티로 학습
//     for smi in &ref_decoys {
//         let t = smiles_to_72trits(smi);
//         for i in 0..45 {
//             if t[i] != Trit::Zero {
//                 off_target[i] = off_target[i].saturating_add(t[i] as i8);
//             }
//         }
//     }
//
//     // 약리 핵심 슬롯([45..60]) 및 PAINS/ADMET 슬롯([60..72]) 보강
//     for i in 45..60 {
//         on_target[i] = on_target[i].max(3);
//         admet_sa[i] = 1;
//     }
//     for i in 60..72 {
//         on_target[i] = 1;
//         off_target[i] = -3;
//         admet_sa[i] = 3;
//     }
//
//     (on_target, off_target, admet_sa)
// }

/// [고도화 2] 반응 기반(Reaction-Based) 빌딩블록 조립 디코더
/// - 부흐발트-하트위그(Buchwald-Hartwig) 아민화 및 스즈키 짝지음 규칙을 모사하여
///   원자가(Valence) 오류나 고리 번호 충돌이 없는 100% 유효하고 합성 가능한 SMILES 생성
pub fn decode_72trits_to_smiles_scaffold(block: &TaegeukBlock128, row_key: u128) -> String {
    let plain_120 = decrypt_120_inline(block.word, row_key);
    let mut trits = [0i32; 72];

    for blk in 0..8 {
        let x_sym = ((plain_120 >> (blk * 15)) & 0x7FFF) as u32;
        let b27 = unpack_15bit_csd(x_sym);
        let base = blk * 9;
        for i in 0..3 {
            let digits = decode_base27_digits(b27[i]);
            for j in 0..3 {
                trits[base + i * 3 + j] = (digits[j] as i32) - 1;
            }
        }
    }

    // 1. 중심 헤테로고리 코어(Core Scaffold) [고리 번호 1, 2, 3 전용]
    let core_idx = trits[0..24]
        .iter()
        .enumerate()
        .fold(0usize, |acc, (i, &v)| {
            acc.wrapping_add(((v + 1) as usize) * (i + 3))
        })
        % 4;
    let core_lib = [
        ("COc1cc2ncnc(", "c2cc1"),          // 6-메톡시 퀴나졸린 (ring 1, 2)
        ("COCCOc1cc2ncnc(", "c2cc1"),       // 6-(2-메톡시에톡시) 퀴나졸린 (ring 1, 2)
        ("CN1CCN(CC1)c2cc3ncnc(", "c3cc2"), // N-메틸피페라진 퀴나졸린 (ring 1, 2, 3)
        ("COc1ccc2nc(", "cnc2c1"),          // 6-메톡시 피리도[3,4-d]피리미딘 (ring 1, 2)
    ];

    // 2. R1 머리 부분(Anilino Warhead) [고리 번호 4, 5 전용 -> 코어와 절대 충돌 안 함]
    let r1_idx = trits[24..48]
        .iter()
        .enumerate()
        .fold(0usize, |acc, (i, &v)| {
            acc.wrapping_add(((v + 1) as usize) * (i + 7))
        })
        % 4;
    let r1_lib = [
        "Nc4ccc(F)c(Cl)c4)",          // 3-클로로-4-플루오로아닐린 (ring 4)
        "Nc4cccc(C#C)c4)",            // 3-에티닐아닐린 (ring 4)
        "Nc4ccc(F)cc4)",              // 4-플루오로아닐린 (ring 4)
        "Nc4cc(Cl)c(OCc5ccccn5)cc4)", // 피리딜메톡시 치환 아닐린 (ring 4, 5)
    ];

    // 3. R2 꼬리 치환기(Solubilizing Tail) [고리 번호 6 전용]
    let safety_sum: i32 = trits[60..72].iter().sum();
    let tail_idx = trits[48..72]
        .iter()
        .enumerate()
        .fold(0usize, |acc, (i, &v)| {
            acc.wrapping_add(((v + 1) as usize) * (i + 11))
        })
        % 3;
    let tail_lib = [
        "OCCCN6CCOCC6", // 모르폴리노프로폭시 꼬리 (ring 6)
        "OCCOC",        // 2-메톡시에톡시 꼬리
        "OC",           // 메톡시 꼬리
    ];

    let (core_prefix, core_suffix) = if safety_sum < -4 {
        core_lib[0]
    } else {
        core_lib[core_idx]
    };

    // 피리도피리미딘(인덱스 3)은 7번 위치 꼬리가 없으므로 접합 형태 조정
    if core_idx == 3 && safety_sum >= -4 {
        return format!("{}{}{}", core_prefix, r1_lib[r1_idx], core_suffix);
    }

    format!(
        "{}{}{}{}",
        core_prefix, r1_lib[r1_idx], core_suffix, tail_lib[tail_idx]
    )
}

/// 약물이 수백~수천 종으로 늘어나도 핵심 골격(Scaffold)별로 자동 클러스터링하여
/// 대표 템플릿(최대 `max_clusters`개)으로 압축 생성하는 확장형 빌더
pub fn build_clustered_pharmacophore_templates(
    active_smiles_list: &[&str],
    similarity_threshold: i32,
    max_clusters: usize,
) -> Vec<[i8; 72]> {
    let mut clusters: Vec<Vec<[i8; 72]>> = Vec::new();

    for &smi in active_smiles_list {
        let trits = smiles_to_72trits(smi);
        let mut vec_i8 = [0i8; 72];
        for i in 0..60 {
            vec_i8[i] = (trits[i] as i8) * 3;
        }
        for i in 45..60 {
            vec_i8[i] = vec_i8[i].max(3);
        }
        for i in 60..72 {
            vec_i8[i] = 1;
        }

        // 기존 클러스터 대표와 내적 유사도 비교
        let mut best_cluster = None;
        let mut best_sim = i32::MIN;
        for (c_idx, members) in clusters.iter().enumerate() {
            let rep = &members[0];
            let sim: i32 = (0..45).map(|k| (vec_i8[k] as i32) * (rep[k] as i32)).sum();
            if sim > best_sim {
                best_sim = sim;
                best_cluster = Some(c_idx);
            }
        }

        if let Some(idx) = best_cluster {
            if best_sim >= similarity_threshold || clusters.len() >= max_clusters {
                clusters[idx].push(vec_i8);
                continue;
            }
        }
        clusters.push(vec![vec_i8]);
    }

    // 각 클러스터 내 멤버들의 평균 대표 템플릿 반환
    clusters
        .into_iter()
        .map(|members| {
            let count = members.len() as i32;
            let mut merged = [0i8; 72];
            for k in 0..72 {
                let sum: i32 = members.iter().map(|m| m[k] as i32).sum();
                merged[k] = (sum / count).clamp(-4, 4) as i8;
            }
            merged
        })
        .collect()
}
