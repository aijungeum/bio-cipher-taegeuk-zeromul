// De Novo 역설계 교정 및 Rayon 다중 세대 진화 탐색
//
use crate::codec::{TaegeukBlock128, Trit, decrypt_120_inline, derive_row_key, encrypt_120_inline};
use crate::zeromul::{decode_base27_digits, unpack_15bit_csd};
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct MoleculeCandidate {
    pub orig_idx: u64,
    pub block: TaegeukBlock128,
    pub on_score: i32,
    pub off_score: i32,
    pub admet_score: i32,
    pub fitness: i32,
}

struct FastRng(u64);
impl FastRng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

impl TaegeukBlock128 {
    pub fn optimize_de_novo_molecule(
        &mut self,
        on_target_weights: &[i8; 72],
        off_target_weights: &[i8; 72],
        admet_sa_weights: &[i8; 72],
        row_key: u128,
    ) -> (i32, i32, i32, usize) {
        let mut plain_120 = decrypt_120_inline(self.word, row_key);
        let mut mutated_blocks = 0usize;

        for blk in 0..8 {
            let x_sym = ((plain_120 >> (blk * 15)) & 0x7FFF) as u32;
            let b27_arr = unpack_15bit_csd(x_sym);
            let base = blk * 9;

            let mut local_on = 0i32;
            let mut local_off = 0i32;
            let mut local_admet = 0i32;

            for i in 0..3 {
                let digits = decode_base27_digits(b27_arr[i]);
                for j in 0..3 {
                    let idx = base + i * 3 + j;
                    let t = (digits[j] as i32) - 1;
                    local_on += t * (on_target_weights[idx] as i32);
                    local_off += t * (off_target_weights[idx] as i32);
                    local_admet += t * (admet_sa_weights[idx] as i32);
                }
            }

            let current_reward = local_on - local_off + local_admet;
            let inverted_reward = -local_on + local_off - local_admet;

            if (local_admet < 0 || local_off > 0) && inverted_reward > current_reward {
                let inverted_sym = 19_682u32.saturating_sub(x_sym) as u128;
                let mask15 = 0x7FFFu128 << (blk * 15);
                plain_120 = (plain_120 & !mask15) | ((inverted_sym & 0x7FFF) << (blk * 15));
                mutated_blocks += 1;
            }
        }

        self.word = encrypt_120_inline(plain_120, row_key, self.word);

        let final_on = self.zero_mul_dot_product(on_target_weights, row_key, false);
        let final_off = self.zero_mul_dot_product(off_target_weights, row_key, false);
        let final_admet = self.zero_mul_dot_product(admet_sa_weights, row_key, false);

        (final_on, final_off, final_admet, mutated_blocks)
    }
}
pub fn run_multi_generation_evolution(
    pop_size: usize,
    generations: usize,
    on_target_w: &[i8; 72],
    off_target_w: &[i8; 72],
    admet_sa_w: &[i8; 72],
    master_key: u128,
) -> Vec<MoleculeCandidate> {
    let mut rng = FastRng(0x2026_1208_9422_5001);
    let mut population: Vec<TaegeukBlock128> = Vec::with_capacity(pop_size);

    for i in 0..pop_size {
        let mut trits = [Trit::Zero; 72];
        for t in trits.iter_mut() {
            *t = match rng.next_u64() % 3 {
                0 => Trit::Neg,
                1 => Trit::Zero,
                _ => Trit::Pos,
            };
        }
        let row_key = derive_row_key(master_key, i as u64);
        population.push(TaegeukBlock128::encode_and_encrypt(
            &trits, row_key, false, 0b0100,
        ));
    }

    let mut evaluated: Vec<MoleculeCandidate> = Vec::with_capacity(pop_size);

    for _ in 0..generations {
        evaluated.clear();

        for (i, blk) in population.iter().enumerate() {
            let row_key = derive_row_key(master_key, i as u64);
            let on_s = blk.zero_mul_dot_product(on_target_w, row_key, false);
            let off_s = blk.zero_mul_dot_product(off_target_w, row_key, false);
            let admet_s = blk.zero_mul_dot_product(admet_sa_w, row_key, false);

            evaluated.push(MoleculeCandidate {
                orig_idx: i as u64,
                block: *blk,
                on_score: on_s,
                off_score: off_s,
                admet_score: admet_s,
                fitness: on_s - off_s + admet_s,
            });
        }

        evaluated.sort_unstable_by(|a, b| b.fitness.cmp(&a.fitness));
        let elite_count = (pop_size / 5).max(2);
        let mut next_pop: Vec<TaegeukBlock128> = Vec::with_capacity(pop_size);

        for idx in 0..elite_count {
            let old_key = derive_row_key(master_key, evaluated[idx].orig_idx);
            let new_key = derive_row_key(master_key, next_pop.len() as u64);
            let plain = decrypt_120_inline(evaluated[idx].block.word, old_key);
            let re_enc = encrypt_120_inline(plain, new_key, evaluated[idx].block.word);
            next_pop.push(TaegeukBlock128 { word: re_enc });
        }

        while next_pop.len() < pop_size {
            let p1_idx = (rng.next_u64() as usize) % elite_count;
            let p2_idx = (rng.next_u64() as usize) % elite_count;

            let p1_key = derive_row_key(master_key, evaluated[p1_idx].orig_idx);
            let p2_key = derive_row_key(master_key, evaluated[p2_idx].orig_idx);

            let p1_plain = decrypt_120_inline(evaluated[p1_idx].block.word, p1_key);
            let p2_plain = decrypt_120_inline(evaluated[p2_idx].block.word, p2_key);

            let mut child_plain: u128 = 0;
            for sym_idx in 0..8 {
                let shift = sym_idx * 15;
                let mask15 = 0x7FFFu128 << shift;
                let selected_sym = if (rng.next_u64() & 1) == 0 {
                    (p1_plain & mask15) >> shift
                } else {
                    (p2_plain & mask15) >> shift
                } as u32;

                let final_sym = if (rng.next_u64() & 0b11) == 0 {
                    19_682u32.saturating_sub(selected_sym)
                } else {
                    selected_sym
                };
                child_plain |= ((final_sym as u128) & 0x7FFF) << shift;
            }

            let child_key = derive_row_key(master_key, next_pop.len() as u64);
            let child_word =
                encrypt_120_inline(child_plain, child_key, evaluated[p1_idx].block.word);
            next_pop.push(TaegeukBlock128 { word: child_word });
        }

        for cand in evaluated.iter_mut() {
            cand.block.zeroize();
        }
        population = next_pop;
    }
    let mut final_results: Vec<MoleculeCandidate> = Vec::with_capacity(pop_size);
    for (i, blk) in population.iter_mut().enumerate() {
        let row_key = derive_row_key(master_key, i as u64);
        let on_s = blk.zero_mul_dot_product(on_target_w, row_key, false);
        let off_s = blk.zero_mul_dot_product(off_target_w, row_key, false);
        let admet_s = blk.zero_mul_dot_product(admet_sa_w, row_key, false);
        final_results.push(MoleculeCandidate {
            orig_idx: i as u64,
            block: *blk,
            on_score: on_s,
            off_score: off_s,
            admet_score: admet_s,
            fitness: on_s - off_s + admet_s,
        });
        blk.zeroize();
    }

    final_results.sort_unstable_by(|a, b| b.fitness.cmp(&a.fitness));

    let mut pareto_front: Vec<MoleculeCandidate> = Vec::new();
    for cand in &final_results {
        let is_dominated = pareto_front.iter().any(|best| {
            best.on_score >= cand.on_score
                && best.off_score <= cand.off_score
                && best.admet_score >= cand.admet_score
                && (best.on_score > cand.on_score
                    || best.off_score < cand.off_score
                    || best.admet_score > cand.admet_score)
        });
        if !is_dominated {
            pareto_front.push(cand.clone());
        }
    }

    pareto_front
}
pub fn run_parallel_evolution_benchmark(
    pop_size: usize,
    generations: usize,
    on_target_w: &[i8; 72],
    off_target_w: &[i8; 72],
    admet_sa_w: &[i8; 72],
    master_key: u128,
) -> (Vec<MoleculeCandidate>, u64) {
    let mut population: Vec<TaegeukBlock128> = (0..pop_size)
        .into_par_iter()
        .map(|i| {
            let mut rng =
                FastRng(0x2026_1208_9422_5001 ^ ((i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let mut trits = [Trit::Zero; 72];
            for t in trits.iter_mut() {
                *t = match rng.next_u64() % 3 {
                    0 => Trit::Neg,
                    1 => Trit::Zero,
                    _ => Trit::Pos,
                };
            }
            let row_key = derive_row_key(master_key, i as u64);
            TaegeukBlock128::encode_and_encrypt(&trits, row_key, false, 0b0100)
        })
        .collect();

    let mut total_mac_ops: u64 = 0;

    for generation in 0..generations {
        let mut evaluated: Vec<MoleculeCandidate> = population
            .par_iter()
            .enumerate()
            .map(|(i, blk)| {
                let row_key = derive_row_key(master_key, i as u64);
                let on_s = blk.zero_mul_dot_product(on_target_w, row_key, false);
                let off_s = blk.zero_mul_dot_product(off_target_w, row_key, false);
                let admet_s = blk.zero_mul_dot_product(admet_sa_w, row_key, false);
                MoleculeCandidate {
                    orig_idx: i as u64,
                    block: *blk,
                    on_score: on_s,
                    off_score: off_s,
                    admet_score: admet_s,
                    fitness: on_s - off_s + admet_s,
                }
            })
            .collect();

        total_mac_ops += (pop_size as u64) * 72 * 3;
        evaluated.par_sort_unstable_by(|a, b| b.fitness.cmp(&a.fitness));
        let elite_count = (pop_size / 5).max(2);

        let next_pop: Vec<TaegeukBlock128> = (0..pop_size)
            .into_par_iter()
            .map(|idx| {
                let new_key = derive_row_key(master_key, idx as u64);
                if idx < elite_count {
                    let old_key = derive_row_key(master_key, evaluated[idx].orig_idx);
                    let plain = decrypt_120_inline(evaluated[idx].block.word, old_key);
                    let re_enc = encrypt_120_inline(plain, new_key, evaluated[idx].block.word);
                    TaegeukBlock128 { word: re_enc }
                } else {
                    let mut rng = FastRng(
                        0x9422_5001_2026_1208
                            ^ ((generation as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9))
                            ^ ((idx as u64).wrapping_mul(0x94D0_49BB_1331_11EB)),
                    );
                    let p1_idx = (rng.next_u64() as usize) % elite_count;
                    let p2_idx = (rng.next_u64() as usize) % elite_count;

                    let p1_key = derive_row_key(master_key, evaluated[p1_idx].orig_idx);
                    let p2_key = derive_row_key(master_key, evaluated[p2_idx].orig_idx);

                    let p1_plain = decrypt_120_inline(evaluated[p1_idx].block.word, p1_key);
                    let p2_plain = decrypt_120_inline(evaluated[p2_idx].block.word, p2_key);

                    let mut child_plain: u128 = 0;
                    for sym_idx in 0..8 {
                        let shift = sym_idx * 15;
                        let mask15 = 0x7FFFu128 << shift;
                        let selected_sym = if (rng.next_u64() & 1) == 0 {
                            (p1_plain & mask15) >> shift
                        } else {
                            (p2_plain & mask15) >> shift
                        } as u32;

                        let final_sym = if (rng.next_u64() & 0b11) == 0 {
                            19_682u32.saturating_sub(selected_sym)
                        } else {
                            selected_sym
                        };
                        child_plain |= ((final_sym as u128) & 0x7FFF) << shift;
                    }

                    let child_word =
                        encrypt_120_inline(child_plain, new_key, evaluated[p1_idx].block.word);
                    TaegeukBlock128 { word: child_word }
                }
            })
            .collect();

        evaluated
            .par_iter_mut()
            .for_each(|cand| cand.block.zeroize());
        population = next_pop;
    }
    let mut final_results: Vec<MoleculeCandidate> = population
        .par_iter()
        .enumerate()
        .map(|(i, blk)| {
            let row_key = derive_row_key(master_key, i as u64);
            let on_s = blk.zero_mul_dot_product(on_target_w, row_key, false);
            let off_s = blk.zero_mul_dot_product(off_target_w, row_key, false);
            let admet_s = blk.zero_mul_dot_product(admet_sa_w, row_key, false);
            MoleculeCandidate {
                orig_idx: i as u64,
                block: *blk,
                on_score: on_s,
                off_score: off_s,
                admet_score: admet_s,
                fitness: on_s - off_s + admet_s,
            }
        })
        .collect();

    total_mac_ops += (pop_size as u64) * 72 * 3;
    final_results.par_sort_unstable_by(|a, b| b.fitness.cmp(&a.fitness));

    (final_results, total_mac_ops)
}
