use crate::codec::{TaegeukBlock128, Trit, decrypt_120_inline};
use crate::zeromul::{decode_base27_digits, unpack_15bit_csd};

/// SMILES 문자열에서 72개 핵심 약물작용기(Pharmacophore) 및 독성 모티프를 추출하여 균형 트릿 {-1, 0, +1}로 변환
/// - [0..17]  : 핵심 헤테로고리 및 방향족 스캐폴드 (퀴나졸린, 피리미딘, 벤젠 고리 밀도)
/// - [18..35] : 수소결합 주개/받개 (N, O, NH, OH - 표적 키나아제 힌지 영역 결합 필수)
/// - [36..53] : 할로겐 및 소수성 포켓 치환기 (F, Cl, Br, 삼불화메틸 등)
/// - [54..71] : ADMET/SA 안전성 및 독성 경보 (니트로기 NO2, 과도한 지용성 사슬, 반응성 알데히드/티올 등)
pub fn smiles_to_72trits(smiles: &str) -> [Trit; 72] {
    let mut trits = [Trit::Zero; 72];
    let bytes = smiles.as_bytes();
    let len = bytes.len();

    // 1. 화학적 특징 카운트 추출
    let aromatic_c = bytes.iter().filter(|&&b| b == b'c').count();
    let aromatic_n = bytes.iter().filter(|&&b| b == b'n').count();
    let aliph_n = bytes.iter().filter(|&&b| b == b'N').count();
    let oxygen = bytes.iter().filter(|&&b| b == b'O' || b == b'o').count();
    let fluorine = bytes.iter().filter(|&&b| b == b'F').count();
    let chlorine = smiles.matches("Cl").count();
    let bromine = smiles.matches("Br").count();
    let sulfur = bytes.iter().filter(|&&b| b == b'S' || b == b's').count();
    let rings = bytes.iter().filter(|&&b| b.is_ascii_digit()).count() / 2;

    // 독성·부작용 구조경보(Structural Alerts) 탐지
    let has_nitro = smiles.contains("[N+](=O)[O-]") || smiles.contains("N(=O)=O");
    let has_aldehyde =
        smiles.contains("C=O") && !smiles.contains("NC=O") && !smiles.contains("OC=O");
    let has_thiol = smiles.contains("SH") || (sulfur > 1 && !smiles.contains("S(=O)(=O)"));
    let long_aliphatic_chain = smiles.contains("CCCCCCCC"); // 과도한 LogP -> hERG 심장독성 및 용해도 저하 유발
    let heavy_halogens = bromine + chlorine;

    // [슬롯 0..18] 방향족 고리 및 질소 헤테로고리 스캐폴드 (EGFR 퀴나졸린/피리미딘 핵심 코어)
    for i in 0..18 {
        trits[i] = if i < aromatic_n * 4 && aromatic_c >= 6 {
            Trit::Pos // 질소 포함 방향족 고리 (표적 결합 핵심)
        } else if i < rings * 3 && rings <= 4 {
            Trit::Pos // 적정 고리 개수 (1~4개)
        } else if rings > 5 {
            Trit::Neg // 과도한 다환 방향족 (용해도 저하 패널티)
        } else {
            Trit::Zero
        };
    }

    // [슬롯 18..36] 수소결합 주개/받개 (HBD / HBA - Lipinski Rule of 5 반영)
    let h_bond_atoms = aromatic_n + aliph_n + oxygen;
    for i in 18..36 {
        let offset = i - 18;
        trits[i] = if offset < h_bond_atoms * 2 && h_bond_atoms <= 8 {
            Trit::Pos // 최적 수소결합 네트워크 (2~8개)
        } else if h_bond_atoms > 10 {
            Trit::Neg // 과도한 극성 -> 세포막/BBB 투과 실패
        } else {
            Trit::Zero
        };
    }

    // [슬롯 36..54] 할로겐 및 선택성 치환기 (F, Cl 등 소수성 포켓 안착)
    for i in 36..54 {
        let offset = i - 36;
        trits[i] = if offset < (fluorine + chlorine) * 4 && (fluorine + chlorine) <= 3 {
            Trit::Pos // 적정 불소/염소 치환 (대사 안정성 및 결합력 증대)
        } else if heavy_halogens >= 3 {
            Trit::Neg // 과도한 중할로겐 -> 간독성(DILI) 위험
        } else {
            Trit::Zero
        };
    }

    // [슬롯 54..72] ADMET 안전성 및 합성 용이성(SA Score)
    for i in 54..72 {
        let offset = i - 54;
        if (has_nitro && offset < 6)
            || (long_aliphatic_chain && offset >= 6 && offset < 12)
            || ((has_aldehyde || has_thiol) && offset >= 12)
            || len > 85
        {
            trits[i] = Trit::Neg; // 독성 구조경보 또는 분자량 초과
        } else if offset < 12 && !has_nitro && !long_aliphatic_chain {
            trits[i] = Trit::Pos; // 깨끗한 약물유사성(Drug-likeness) 프로파일
        } else {
            trits[i] = Trit::Zero;
        }
    }

    trits
}

/// 표적 단백질(EGFR 티로신 키나아제 저해제 기준)의 실제 약물작용기 채점 가중치 생성
pub fn build_egfr_pharmacophore_weights() -> ([i8; 72], [i8; 72], [i8; 72]) {
    let mut on_target = [0i8; 72]; // EGFR 키나아제 결합 포켓 친화도
    let mut off_target = [0i8; 72]; // hERG 심장 칼륨 채널 부작용 결합력
    let mut admet_sa = [0i8; 72]; // 간독성(DILI) 회피 및 합성 용이성

    for i in 0..72 {
        match i {
            0..=17 => {
                // 헤테로방향족 스캐폴드: 표적 결합에 매우 중요(+3)
                on_target[i] = 3;
                off_target[i] = 0;
                admet_sa[i] = 1;
            }
            18..=35 => {
                // 수소결합 네트워크: 힌지 결합 필수(+2), 극성 균형으로 hERG 회피(-1)
                on_target[i] = 2;
                off_target[i] = -1;
                admet_sa[i] = 1;
            }
            36..=53 => {
                // 불소/염소 선택성 치환기: 소수성 포켓 안착(+2)
                on_target[i] = 2;
                off_target[i] = 0;
                admet_sa[i] = 1;
            }
            _ => {
                // ADMET/독성 영역: 독성 경보(-1 트릿)가 들어오면 강한 부작용(+3) 및 안전성 감점(+3)
                on_target[i] = 1;
                off_target[i] = -3; // Pos(+1) 안전 프로파일일 때 부작용 감소(-3), Neg(-1) 독성일 때 부작용 증가(+3)
                admet_sa[i] = 3;
            }
        }
    }

    (on_target, off_target, admet_sa)
}

/// 역설계된 최적 72트릿 지문을 다시 실제 합성 가능한 SMILES 화학 구조 스캐폴드로 디코딩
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

    let core_score: i32 = trits[0..18].iter().sum();
    let hbond_score: i32 = trits[18..36].iter().sum();
    let halogen_score: i32 = trits[36..54].iter().sum();
    let safety_score: i32 = trits[54..72].iter().sum();

    let core = if core_score >= 6 {
        "c1ncnc2cc(OCC)c(OCC)cc12" // 4-아미노퀴나졸린 핵심 골격 (엘로티닙/제피티닙 코어)
    } else if core_score >= 0 {
        "c1cncnc1" // 피리미딘 골격
    } else {
        "c1ccccc1" // 단순 벤젠 고리
    };

    let linker = if hbond_score >= 4 {
        "Nc3ccc(" // 힌지 영역 수소결합 아민 링커
    } else {
        "Oc3ccc("
    };

    let substituent = if halogen_score >= 4 {
        "F)c(Cl)c3" // 3-클로로-4-플루오로 아닐린 (고선택성 결합 치환기)
    } else if halogen_score >= 0 {
        "F)cc3" // 4-플루오로 아닐린
    } else {
        "CCCCCCCC)cc3" // 비최적 긴 알킬 사슬
    };

    let tail = if safety_score >= 6 {
        "" // 독성 작용기 없는 클린 구조
    } else {
        "[N+](=O)[O-]" // 독성 경보 잔존
    };

    format!("{}{}{}{}", core, linker, substituent, tail)
}
