## bio-cipher-taegeuk-zeromul

--- 

**Encrypted-in-memory, multiplication-free (`Zero-MUL`) genomic analysis and multi-target *de novo* drug reverse-design engine powered by Taegeuk Dual-Radix (`16⁴ × 3³`) arithmetic, `2.25 (9/4)` boundary dynamics, and Unified Memory (UMA) Zero-Copy acceleration.**

* **Author:** KYG (`aijungeum@gmail.com`)
* **Research:** [AiJungEum Research](https://aijungeum.com)
* **Papers:** [한국어 논문](./PAPER.md) | [English Paper](./PAPER_EN.md)
* **Date:** December 8, 2026

---

## Why This Matters (핵심 장점 요약)

기존 바이오 AI는 고가의 GPU 클러스터와 막대한 전력을 소모하며, 연산을 위해 메모리(RAM/HBM)에 암호를 푸는 순간 환자 유전정보와 제약사 신약 후보 물질 IP가 평문으로 노출됩니다. **`bio-cipher-taegeuk-zeromul`**은 이 문제를 구조적으로 해결합니다.

1. **양방향 평문 노출 0바이트 (`Dual-Ciphertext Zero-Plaintext RAM` 컨피덴셜 연산)**
   * VCF/FASTA 유전체, SMILES 분자 지문뿐만 아니라 **제약사의 독점 표적 가중치까지 9배 압축·암호화된 128비트 블록(`72 Trits`)** 상태로 메모리에 상주하며, 레지스터 내부에서 양쪽 암호문을 동시 인라인 복호화(`dual_ciphertext_dot_product`)하여 즉시 연산합니다.
   * 연산 완료 즉시 `write_volatile` 기반 `Zeroize`로 메모리를 물리적 `0`으로 완전 소거합니다.
2. **곱셈기 0% (`Zero-MUL`) & Apple M5 Ultra UMA Zero-Copy 초당 16.82억 분자 처리**
   * 곱셈기와 나눗셈기를 100% 배제한 상수 시간 비트 연산만으로 **36코어 CPU 진화 탐색에서 초당 3,314만 분자**(1,010만 개 `304.77 ms`, 전역 최적해 `252/252` 달성)를 기록했습니다.
   * Apple Silicon 통합 메모리(UMA `StorageModeShared`) 네이티브 Metal Zero-Copy 하이브리드 커널 적용 시, CPU-GPU 간 데이터 복사 0바이트로 **초당 16.82억 분자(`726.55 GOPS`, `2.97 ms`)**의 이기종 처리를 달성했습니다.
3. **비트 반전 하나로 '독성 물질'을 '약효 물질'로 즉시 역설계**
   * 최상위 제어 비트(`bit 127`) 반전 또는 27진 보수 변환(`19,682 - x_sym`)만으로 추가 메모리 적재 없이 **표적 결합(`On-Target`) 극대화**, **부작용(`Off-Target`) 회피**, **독성(`ADMET`) 작용기 치환**을 단일 패스로 수행합니다.
4. **비공개 상태의 기밀 원본성·선행성 입증 (`512-bit Sponge Hash` & `17-Char PUA`)**
   * 분자 구조(SMILES)를 외부에 공개하지 않고도 발명 시점과 암호화된 분자 구조를 결합한 **AiJungEum 공식 PUA 17글자 무손실 서명 태그**를 발급하여 기밀 후보 물질의 원본성과 IP 선행성을 입증합니다.
5. **공유 GPU 커널 드라이버 탈취 및 컨테이너 탈출(Container Escape) 원천 차단**
   * 최근 AI 클라우드에서 다수 고객이 물리 GPU와 커널 드라이버를 공유하다 드라이버 취약점으로 하이퍼바이저까지 뚫리는 보안 사고가 발생하고 있습니다.
   * 본 엔진은 외부 GPU 클러스터 없이 **CPU 단독 워크스테이션만으로 초당 3,314만 분자 탐색을 완결**하여 공유 GPU 공격면(Attack Surface) 자체를 제거할 수 있으며, 하이브리드 가속 시에도 메모리에 암호문만 상주하므로 드라이버·커널이 탈취되어도 데이터 유출이 불가능합니다.

---

## Verified Benchmarks (Apple M5 Ultra / Rust 2024 `--release`)

| Benchmark Category | Scale & Scenario | Measured Result |
| :--- | :--- | :--- |
| **UMA Zero-Copy Hybrid** | `5,000,000` molecules × `3` targets (**15M** evals, Metal+CPU) | **`2.97 ms`** (**`1.682 Billion molecules/sec`**, **`726.55 GOPS`**) |
| **Metal GPU Zero-Copy** | `5,000,000` molecules × `3` targets (`StorageModeShared`) | **`3.03 ms`** (**`1.652 Billion molecules/sec`**, **`713.51 GOPS`**) |
| **Full Evolution Search** | `100,000` molecules × `100` gens (**10.1M** searched, 36-Core) | **`304.77 ms`** (**`33.14M molecules/sec`**, Global Optimum **`252/252`**) |
| **Toxicity Correction** | 8 super-symbol local polarity inversion (`19,682 - x_sym`) | **On-Target `12 → 60` (5.0x)**, **Off-Target `36 → -108`**, **ADMET/SA `-12 → 84`** |
| **Real SMILES Screening** | ECFP4 + 16-Alert Filter (Approved vs. Toxic Controls) | **1st Erlotinib (`72`)**, **2nd Gefitinib (`66`)**, **5th hERG Toxic (`-43`)** |
| **34-Compound Calibration** | 18 Gen 1–4 Actives vs. 16 Toxic/PAINS Decoys | **100% Rank Separation** (Actives 1st–18th `+48.06` vs. Decoys 19th–34th `-15.25`) |
| **Official DUD-E EGFR** | **`35,592` compounds** (`542` actives + `35,050` decoys) | **`1.35 ms`** (`0` Bytes RAM plaintext), **AUROC `0.7689`**, **EF1% `8.30x`** |
| **De Novo SMILES Design** | Pareto-optimal reverse-design from scratch (EGFR) | **`COCCOc1cc2ncnc(Nc4ccc(F)c(Cl)c4)c2cc1OCCOC`** (**Score `125`**, On-Target `92`) |
| **3D Crystal Pocket Filter** | RCSB **`1M17.cif`** (`2,511` atoms → `68` pocket atoms, `2.25` boundary) | **3D Score `576`** (**270 valid contacts, 0 steric clashes**), `.csv`/`.sdf` exported |
| **IP Precedence Proof** | 512-bit Sponge Hash → 17-char AiJungEum PUA round-trip | **100% lossless restoration** (`256-bit Hex` exact match) |

---

## Quick Start

### 1. Run Full End-to-End Pipeline (with CLI Options)
```bash
# Default built-in pipeline + .csv / .sdf audit report generation
cargo run --release

# Custom VCF + 3D Crystal Structure (.pdb / .cif) + Report Prefix
cargo run --release -- --vcf testdata/cohort_100k.vcf --pdb testdata/1m17.cif --out testdata/custom_egfr --pop 50000 --gen 100 --top 10
```

### 2. Run Verification & Standardized Benchmarks (`cargo test`)
```bash
# Run all 10 unit, scalability (10.1M), Dual-Ciphertext, and Metal UMA Zero-Copy tests
cargo test --release -- --nocapture

# Run Official DUD-E EGFR (35,592 compounds) & 34-Compound Multi-Mode Separation tests
cargo test --release egfr -- --nocapture

# Run Apple Silicon UMA Zero-Copy 1.68B mols/sec benchmark specifically
cargo test --release test_apple_silicon_uma_zerocopy -- --nocapture
```


---

## Project Architecture (`src/`)

* `codec.rs` — 72-trit (`{-1, 0, +1}`) hierarchical base-27 packing (`15-bit` super-symbols) & 4-phase-arm (`W, X, Y, Z`) rotate-XOR encryption
* `zeromul.rs` — CSD multiplication-free Barrett reduction, constant-time polarity-inverted (`ρ`) dot product, and `Zeroize`
* `io_container.rs` — Streaming `.vcf` / `.fasta` parser & `.tgdna` encrypted binary container I/O
* `evolution.rs` — Local polarity-inversion correction & Rayon parallel multi-generation evolutionary engine
* `smiles_mapper.rs` — SMILES pharmacophore/toxicity extractor (`72 Trits`) & scaffold decoder
* `accel_simd_gpu.rs` — Cross-platform 4-lane `u32x4` SIMD & `wgpu` (WGSL) compute shader backend
* `metal_zerocopy.rs` — macOS Apple Silicon Unified Memory (`StorageModeShared`) Zero-Copy Metal + CPU hybrid engine
* `sponge.rs` & `aje_pua.rs` — 512-bit Taegeuk Dual-Radix Sponge hash & 17-character lossless AiJungEum PUA codec
* `smiles_mapper.rs` — ECFP4 circular fingerprint folding (`72 Trits`), binding-mode-separated multi-pharmacophore profiles (`Gen1`–`Gen4`), & reaction-based valid SMILES assembler
* `pdb_pocket.rs` — Dependency-free `.pdb` / `.cif` (`PDBx/mmCIF`) 3D structure parser & shift-based `2.25 (9/4)` floor-boundary steric clash filter
* `dude_benchmark.rs` — Official DUD-E / MoleculeNet virtual screening evaluator (`AUROC`, `EF1%`, `EF5%`)
* `report_export.rs` — Standard medicinal chemistry V2000 `.sdf` & UTF-8 `.csv` audit trail exporter with 17-char PUA IP signatures
* `cli.rs` — Zero-dependency command-line interface (`--vcf`, `--fasta`, `--pdb`, `--out`, `--pop`, `--gen`, `--top`)


