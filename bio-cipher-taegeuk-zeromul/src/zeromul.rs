// CSD 무곱셈 바렛 감산기, 극성 반전 내적, Zeroize
//
use crate::codec::{TaegeukBlock128, decrypt_120_inline};

/// 15비트 슈퍼심볼을 3개의 Base-27 심볼로 무곱셈 분해 (CSD Barrett Reduction)
#[inline(always)]
pub fn unpack_15bit_csd(x_sym: u32) -> [u32; 3] {
    let x_mul_23014 = (x_sym << 14) + (x_sym << 13) - (x_sym << 10) - (x_sym << 9) - (x_sym << 5)
        + (x_sym << 2)
        + (x_sym << 1);
    let b2 = x_mul_23014 >> 24;
    let rem = x_sym - ((b2 << 9) + (b2 << 7) + (b2 << 6) + (b2 << 4) + (b2 << 3) + b2);

    let rem_mul_38836 =
        (rem << 15) + (rem << 12) + (rem << 11) - (rem << 6) - (rem << 3) - (rem << 2);
    let b1 = rem_mul_38836 >> 20;
    let b0 = rem - ((b1 << 4) + (b1 << 3) + (b1 << 1) + b1);

    [b0, b1, b2]
}

/// Base-27 심볼을 3개의 3진 디지트 {0, 1, 2}로 상수 시간 디코딩
#[inline(always)]
pub fn decode_base27_digits(sym: u32) -> [u32; 3] {
    let d3 = (sym * 19) >> 9;
    let rem3 = sym - ((d3 << 3) + d3);
    let d2 = (rem3 * 11) >> 5;
    let d1 = rem3 - ((d2 << 1) + d2);
    [d1, d2, d3]
}

impl TaegeukBlock128 {
    #[inline(always)]
    pub fn zero_mul_dot_product(
        &self,
        activations: &[i8; 72],
        row_key: u128,
        external_rho: bool,
    ) -> i32 {
        let header_rho = ((self.word >> 127) & 1) as u32;
        let rho_bit = header_rho ^ (external_rho as u32);
        let plain_120 = decrypt_120_inline(self.word, row_key);
        let mut acc: i32 = 0;

        for blk in 0..8 {
            let x_sym = ((plain_120 >> (blk * 15)) & 0x7FFF) as u32;
            let b27_arr = unpack_15bit_csd(x_sym);
            let base = blk * 9;

            for i in 0..3 {
                let digits = decode_base27_digits(b27_arr[i]);
                for j in 0..3 {
                    let d = digits[j];
                    let active_mask = if d == 1 { 0i32 } else { -1i32 };
                    let neg_bit = if d == 0 { 1u32 } else { 0u32 };

                    let neg_mask = (0u32.wrapping_sub(neg_bit) ^ 0u32.wrapping_sub(rho_bit)) as i32;
                    let final_neg_bit = (neg_bit ^ rho_bit) as i32;

                    let act_val = activations[base + i * 3 + j] as i32;
                    let signed_x = (act_val ^ neg_mask).wrapping_add(final_neg_bit);
                    acc += signed_x & active_mask;
                }
            }
        }
        acc
    }

    pub fn flip_polarity_mode(&mut self) {
        self.word ^= 1u128 << 127;
    }

    pub fn zeroize(&mut self) {
        unsafe {
            std::ptr::write_volatile(&mut self.word, 0u128);
        }
    }
}
