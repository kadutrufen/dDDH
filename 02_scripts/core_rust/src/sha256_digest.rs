//! Pure-Rust FIPS 180-4 SHA-256 streaming hasher (zero external dependencies).

const ROUND_CONSTANTS: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

const INITIAL_HASH_WORDS: [u32; 8] = [
    0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
];

#[derive(Clone)]
pub struct Sha256Hasher {
    state_words: [u32; 8],
    message_block_buffer: [u8; 64],
    buffer_filled_bytes: usize,
    total_processed_bytes: u64,
}

impl Sha256Hasher {
    pub fn new() -> Self {
        Self {
            state_words: INITIAL_HASH_WORDS,
            message_block_buffer: [0u8; 64],
            buffer_filled_bytes: 0,
            total_processed_bytes: 0,
        }
    }

    pub fn update(&mut self, mut input_slice: &[u8]) {
        self.total_processed_bytes = self
            .total_processed_bytes
            .wrapping_add(input_slice.len() as u64);

        if self.buffer_filled_bytes > 0 {
            let bytes_to_copy = (64 - self.buffer_filled_bytes).min(input_slice.len());
            self.message_block_buffer
                [self.buffer_filled_bytes..self.buffer_filled_bytes + bytes_to_copy]
                .copy_from_slice(&input_slice[..bytes_to_copy]);
            self.buffer_filled_bytes += bytes_to_copy;
            input_slice = &input_slice[bytes_to_copy..];
            if self.buffer_filled_bytes == 64 {
                let full_block = self.message_block_buffer;
                self.compress_block(&full_block);
                self.buffer_filled_bytes = 0;
            }
        }

        while input_slice.len() >= 64 {
            let mut full_block = [0u8; 64];
            full_block.copy_from_slice(&input_slice[..64]);
            self.compress_block(&full_block);
            input_slice = &input_slice[64..];
        }

        if !input_slice.is_empty() {
            self.message_block_buffer[..input_slice.len()].copy_from_slice(input_slice);
            self.buffer_filled_bytes = input_slice.len();
        }
    }

    pub fn finalize_bytes(mut self) -> [u8; 32] {
        let total_bit_length = (self.total_processed_bytes as u128) * 8;
        self.message_block_buffer[self.buffer_filled_bytes] = 0x80;
        self.buffer_filled_bytes += 1;

        if self.buffer_filled_bytes > 56 {
            for pad_byte in &mut self.message_block_buffer[self.buffer_filled_bytes..64] {
                *pad_byte = 0;
            }
            let full_block = self.message_block_buffer;
            self.compress_block(&full_block);
            self.buffer_filled_bytes = 0;
        }

        for pad_byte in &mut self.message_block_buffer[self.buffer_filled_bytes..56] {
            *pad_byte = 0;
        }
        let length_big_endian = (total_bit_length as u64).to_be_bytes();
        self.message_block_buffer[56..64].copy_from_slice(&length_big_endian);
        let final_block = self.message_block_buffer;
        self.compress_block(&final_block);

        let mut digest_bytes = [0u8; 32];
        for (word_index, state_word) in self.state_words.iter().enumerate() {
            digest_bytes[word_index * 4..word_index * 4 + 4]
                .copy_from_slice(&state_word.to_be_bytes());
        }
        digest_bytes
    }

    pub fn finalize_hex(self) -> String {
        encode_lowercase_hex(&self.finalize_bytes())
    }

    fn compress_block(&mut self, block_bytes: &[u8; 64]) {
        let mut message_schedule = [0u32; 64];
        for schedule_index in 0..16 {
            message_schedule[schedule_index] = u32::from_be_bytes([
                block_bytes[schedule_index * 4],
                block_bytes[schedule_index * 4 + 1],
                block_bytes[schedule_index * 4 + 2],
                block_bytes[schedule_index * 4 + 3],
            ]);
        }
        for schedule_index in 16..64 {
            let sigma_zero = message_schedule[schedule_index - 15].rotate_right(7)
                ^ message_schedule[schedule_index - 15].rotate_right(18)
                ^ (message_schedule[schedule_index - 15] >> 3);
            let sigma_one = message_schedule[schedule_index - 2].rotate_right(17)
                ^ message_schedule[schedule_index - 2].rotate_right(19)
                ^ (message_schedule[schedule_index - 2] >> 10);
            message_schedule[schedule_index] = message_schedule[schedule_index - 16]
                .wrapping_add(sigma_zero)
                .wrapping_add(message_schedule[schedule_index - 7])
                .wrapping_add(sigma_one);
        }

        let [
            mut word_alpha,
            mut word_beta,
            mut word_gamma,
            mut word_delta,
            mut word_epsilon,
            mut word_zeta,
            mut word_eta,
            mut word_theta,
        ] = self.state_words;

        for round_index in 0..64 {
            let sigma_upper_one = word_epsilon.rotate_right(6)
                ^ word_epsilon.rotate_right(11)
                ^ word_epsilon.rotate_right(25);
            let choose_bits = (word_epsilon & word_zeta) ^ ((!word_epsilon) & word_eta);
            let temp_sum_one = word_theta
                .wrapping_add(sigma_upper_one)
                .wrapping_add(choose_bits)
                .wrapping_add(ROUND_CONSTANTS[round_index])
                .wrapping_add(message_schedule[round_index]);
            let sigma_upper_zero = word_alpha.rotate_right(2)
                ^ word_alpha.rotate_right(13)
                ^ word_alpha.rotate_right(22);
            let majority_bits =
                (word_alpha & word_beta) ^ (word_alpha & word_gamma) ^ (word_beta & word_gamma);
            let temp_sum_two = sigma_upper_zero.wrapping_add(majority_bits);

            word_theta = word_eta;
            word_eta = word_zeta;
            word_zeta = word_epsilon;
            word_epsilon = word_delta.wrapping_add(temp_sum_one);
            word_delta = word_gamma;
            word_gamma = word_beta;
            word_beta = word_alpha;
            word_alpha = temp_sum_one.wrapping_add(temp_sum_two);
        }

        self.state_words[0] = self.state_words[0].wrapping_add(word_alpha);
        self.state_words[1] = self.state_words[1].wrapping_add(word_beta);
        self.state_words[2] = self.state_words[2].wrapping_add(word_gamma);
        self.state_words[3] = self.state_words[3].wrapping_add(word_delta);
        self.state_words[4] = self.state_words[4].wrapping_add(word_epsilon);
        self.state_words[5] = self.state_words[5].wrapping_add(word_zeta);
        self.state_words[6] = self.state_words[6].wrapping_add(word_eta);
        self.state_words[7] = self.state_words[7].wrapping_add(word_theta);
    }
}

impl Default for Sha256Hasher {
    fn default() -> Self {
        Self::new()
    }
}

pub fn encode_lowercase_hex(digest_bytes: &[u8]) -> String {
    const HEX_ALPHABET: &[u8; 16] = b"0123456789abcdef";
    let mut hex_output = String::with_capacity(digest_bytes.len() * 2);
    for &byte_value in digest_bytes {
        hex_output.push(HEX_ALPHABET[(byte_value >> 4) as usize] as char);
        hex_output.push(HEX_ALPHABET[(byte_value & 0x0f) as usize] as char);
    }
    hex_output
}

pub fn compute_sha256_hex(input_bytes: &[u8]) -> String {
    let mut hasher = Sha256Hasher::new();
    hasher.update(input_bytes);
    hasher.finalize_hex()
}

pub fn compute_sha256_string(input_text: &str) -> String {
    compute_sha256_hex(input_text.as_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_nist_fips_180_4_vectors() {
        assert_eq!(
            compute_sha256_string(""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            compute_sha256_string("abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(
            compute_sha256_string("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
            "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
        );
    }

    #[test]
    fn test_streaming_one_million_a() {
        let repeated_chunk = [b'a'; 1000];
        let mut hasher = Sha256Hasher::new();
        for _chunk_index in 0..1000 {
            hasher.update(&repeated_chunk);
        }
        assert_eq!(
            hasher.finalize_hex(),
            "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
        );
    }
}
