//! Zero-dependency entropic codecs for `.ceexp` binary certificates (ADR-0014, schema v3).
//!
//! All codecs mirror the pure-Python reference implementation in `ceexp.certificate` bit for bit:
//!
//! - [`Codec::EliasGammaLuroth`]: encodes $v_k = a_k - 1 \ge 1$ via universal Elias-$\gamma$
//!   (theoretical rate 3.000 bits/term on typical Lüroth expansions).
//! - [`Codec::EliasGammaCf`]: encodes $a_0$ via $\mathrm{ZigZag}(a_0) + 1$ and $a_k \ge 1$ ($k \ge 1$)
//!   via Elias-$\gamma$ (theoretical rate ~3.507 bits/term under Gauss–Kuzmin).
//! - [`Codec::VarlenZigzag`]: byte-aligned variable-length ZigZag encoding for arbitrary-size
//!   signed integers (`engel`, `pierce`, `greedy_egyptian`, and custom sequences).
//!
//! [`TermEncoder`] writes a body one term at a time and [`TermDecoder`] reads it a run of
//! terms at a time; [`encode_terms`] and [`decode_terms`] run them over a whole slice. The
//! Python bridge (contract version 13) uses the streaming types, so that it keeps no
//! `Vec<Int>` of every term of a body.

use crate::KernelError;
use crate::bigint::Int;

/// Binary container magic bytes (`CEEXP\0\x03\n`, ADR-0014).
pub const CEEXP_MAGIC: [u8; 8] = *b"CEEXP\x00\x03\n";

/// Supported zero-dependency term codecs for `.ceexp` v3 containers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Codec {
    /// Elias-$\gamma(a_k - 1)$ for Lüroth expansions ($a_k \ge 2$).
    EliasGammaLuroth,
    /// Elias-$\gamma(\mathrm{ZigZag}(a_0) + 1)$ followed by Elias-$\gamma(a_k)$ for CF ($a_k \ge 1$).
    EliasGammaCf,
    /// Byte-aligned variable-length ZigZag encoding for arbitrary signed integers.
    VarlenZigzag,
}

impl Codec {
    /// Wire identifier stored in the `.ceexp` v3 JSON header.
    pub const fn as_str(self) -> &'static str {
        match self {
            Codec::EliasGammaLuroth => "elias_gamma_luroth",
            Codec::EliasGammaCf => "elias_gamma_cf",
            Codec::VarlenZigzag => "varlen_zigzag",
        }
    }

    /// Parse a wire identifier from a `.ceexp` v3 JSON header.
    pub fn parse(name: &str) -> Result<Self, KernelError> {
        match name {
            "elias_gamma_luroth" => Ok(Codec::EliasGammaLuroth),
            "elias_gamma_cf" => Ok(Codec::EliasGammaCf),
            "varlen_zigzag" => Ok(Codec::VarlenZigzag),
            _ => Err(KernelError::InvalidArgument("unknown .ceexp v3 codec")),
        }
    }
}

struct BitWriter {
    buf: Vec<u8>,
    acc: u8,
    nbits: u8,
}

impl BitWriter {
    fn new() -> Self {
        Self {
            buf: Vec::new(),
            acc: 0,
            nbits: 0,
        }
    }

    #[inline]
    fn write_bit(&mut self, bit: u8) {
        self.acc = (self.acc << 1) | (bit & 1);
        self.nbits += 1;
        if self.nbits == 8 {
            self.buf.push(self.acc);
            self.acc = 0;
            self.nbits = 0;
        }
    }

    fn write_zeros(&mut self, mut count: u64) {
        while count > 0 && self.nbits != 0 {
            self.write_bit(0);
            count -= 1;
        }
        while count >= 8 {
            self.buf.push(0);
            count -= 8;
        }
        while count > 0 {
            self.write_bit(0);
            count -= 1;
        }
    }

    fn write_elias_gamma(&mut self, v: &Int) -> Result<(), KernelError> {
        if !v.is_positive() {
            return Err(KernelError::InvalidArgument(
                "Elias-gamma requires strictly positive integers",
            ));
        }
        let bit_len = v.bit_length();
        let leading_zeros = bit_len - 1;
        self.write_zeros(leading_zeros);
        for i in (0..bit_len).rev() {
            self.write_bit(u8::from(v.test_bit(i)));
        }
        Ok(())
    }

    fn finish(mut self) -> Vec<u8> {
        if self.nbits > 0 {
            self.buf.push(self.acc << (8 - self.nbits));
        }
        self.buf
    }
}

struct BitReader<'a> {
    data: &'a [u8],
    byte_idx: usize,
    bit_idx: u8,
}

impl<'a> BitReader<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self {
            data,
            byte_idx: 0,
            bit_idx: 0,
        }
    }

    fn read_bit(&mut self) -> Result<u8, KernelError> {
        if self.byte_idx >= self.data.len() {
            return Err(KernelError::InvalidArgument("truncated .ceexp bitstream"));
        }
        let bit = (self.data[self.byte_idx] >> (7 - self.bit_idx)) & 1;
        self.bit_idx += 1;
        if self.bit_idx == 8 {
            self.bit_idx = 0;
            self.byte_idx += 1;
        }
        Ok(bit)
    }

    fn read_elias_gamma(&mut self) -> Result<Int, KernelError> {
        let mut zeros: u64 = 0;
        loop {
            let b = self.read_bit()?;
            if b == 1 {
                break;
            }
            zeros += 1;
        }
        let bit_len = zeros + 1;
        if bit_len <= 64 {
            let mut val: u64 = 1;
            for _ in 0..zeros {
                val = (val << 1) | u64::from(self.read_bit()?);
            }
            return Ok(Int::from(val));
        }
        // Arbitrary-precision path: assemble big-endian bits into little-endian bytes.
        let nbytes = bit_len.div_ceil(8) as usize;
        let mut le = vec![0u8; nbytes];
        // Set the leading 1 at bit position `zeros`.
        le[(zeros / 8) as usize] |= 1u8 << (zeros % 8);
        for pos in (0..zeros).rev() {
            if self.read_bit()? == 1 {
                le[(pos / 8) as usize] |= 1u8 << (pos % 8);
            }
        }
        Ok(Int::from_sign_magnitude_le(false, &le))
    }

    fn finish(mut self) -> Result<(), KernelError> {
        if self.bit_idx != 0 {
            while self.bit_idx != 0 {
                if self.read_bit()? != 0 {
                    return Err(KernelError::InvalidArgument(
                        "non-zero trailing padding bits in .ceexp bitstream",
                    ));
                }
            }
        }
        if self.byte_idx != self.data.len() {
            return Err(KernelError::InvalidArgument(
                "trailing unconsumed bytes in .ceexp bitstream",
            ));
        }
        Ok(())
    }
}

fn zigzag_encode(t: &Int) -> Int {
    if !t.is_negative() {
        t + t
    } else {
        let neg_t = -t;
        (&neg_t + &neg_t) - Int::from(1u64)
    }
}

fn zigzag_decode(z: &Int) -> Int {
    if z.is_odd() {
        -((z + Int::from(1u64)).shr_floor(1))
    } else {
        z.shr_floor(1)
    }
}

fn write_uleb128(out: &mut Vec<u8>, mut n: usize) {
    loop {
        let mut byte = (n & 0x7f) as u8;
        n >>= 7;
        if n != 0 {
            byte |= 0x80;
        }
        out.push(byte);
        if n == 0 {
            break;
        }
    }
}

fn read_uleb128(data: &[u8], pos: &mut usize) -> Result<usize, KernelError> {
    let mut result: usize = 0;
    let mut shift: u32 = 0;
    loop {
        if *pos >= data.len() {
            return Err(KernelError::InvalidArgument("truncated LEB128 length"));
        }
        let byte = data[*pos];
        *pos += 1;
        if shift > 0 && byte == 0 {
            return Err(KernelError::InvalidArgument("non-canonical LEB128 length"));
        }
        let low = (byte & 0x7f) as usize;
        if shift >= usize::BITS || (shift + 7 > usize::BITS && (low >> (usize::BITS - shift)) != 0)
        {
            return Err(KernelError::InvalidArgument("LEB128 length overflow"));
        }
        result |= low << shift;
        if (byte & 0x80) == 0 {
            return Ok(result);
        }
        shift += 7;
    }
}

/// The encoder of a `.ceexp` v3 body, one term at a time: [`encode_terms`] in steps, for a
/// caller that reads the terms from elsewhere (the Python bridge reads them from a tuple or
/// a list) and so needs no `Vec<Int>` of them.
pub struct TermEncoder {
    codec: Codec,
    written: usize,
    writer: BitWriter,
}

impl TermEncoder {
    /// An encoder with no term written.
    pub fn new(codec: Codec) -> Self {
        Self {
            codec,
            written: 0,
            writer: BitWriter::new(),
        }
    }

    /// Appends `term`. A term outside the domain of the codec is refused with
    /// `InvalidArgument` and leaves the encoder unusable: its body is then incomplete.
    pub fn push(&mut self, term: &Int) -> Result<(), KernelError> {
        match self.codec {
            Codec::EliasGammaLuroth => {
                if term <= &Int::ONE {
                    return Err(KernelError::InvalidArgument(
                        "elias_gamma_luroth requires all terms >= 2",
                    ));
                }
                self.writer.write_elias_gamma(&(term - &Int::ONE))?;
            }
            Codec::EliasGammaCf => {
                if self.written == 0 {
                    self.writer
                        .write_elias_gamma(&(zigzag_encode(term) + &Int::ONE))?;
                } else {
                    if !term.is_positive() {
                        return Err(KernelError::InvalidArgument(
                            "elias_gamma_cf requires all terms a_k >= 1 for k >= 1",
                        ));
                    }
                    self.writer.write_elias_gamma(term)?;
                }
            }
            Codec::VarlenZigzag => {
                // Byte-aligned: the bit writer never holds a partial byte here.
                let out = &mut self.writer.buf;
                let z = zigzag_encode(term);
                match z.to_u64() {
                    Some(u) if u < 240 => out.push(u as u8),
                    _ => {
                        let (_, bytes) = z.to_sign_magnitude_le();
                        let n = bytes.len();
                        if n <= 15 {
                            out.push((239 + n) as u8);
                        } else {
                            out.push(255u8);
                            write_uleb128(out, n);
                        }
                        out.extend_from_slice(&bytes);
                    }
                }
            }
        }
        self.written += 1;
        Ok(())
    }

    /// The body: the terms written, with the last byte padded by zero bits.
    pub fn finish(self) -> Vec<u8> {
        self.writer.finish()
    }
}

/// Encode a slice of exact integers into a `.ceexp` v3 body using `codec`.
pub fn encode_terms(terms: &[Int], codec: Codec) -> Result<Vec<u8>, KernelError> {
    let mut encoder = TermEncoder::new(codec);
    if codec == Codec::VarlenZigzag {
        encoder.writer.buf.reserve(terms.len());
    }
    for t in terms {
        encoder.push(t)?;
    }
    Ok(encoder.finish())
}

/// The decoder of a `.ceexp` v3 body, a run of terms at a time: [`decode_terms`] in steps,
/// for a caller that hands the terms on as it goes (the Python bridge appends them to a
/// list) and so keeps at most one run of them as `Int`.
pub struct TermDecoder<'a> {
    codec: Codec,
    remaining: usize,
    read: usize,
    bits: BitReader<'a>,
    pos: usize,
}

impl<'a> TermDecoder<'a> {
    /// A decoder of `term_count` terms from `body`. Refuses, with `InvalidArgument`, a
    /// `term_count` that the body cannot hold: at least one bit per term of the
    /// Elias-gamma codecs, one byte per term of `varlen_zigzag`.
    pub fn new(body: &'a [u8], term_count: usize, codec: Codec) -> Result<Self, KernelError> {
        match codec {
            Codec::EliasGammaLuroth | Codec::EliasGammaCf => {
                if term_count > body.len().saturating_mul(8) {
                    return Err(KernelError::InvalidArgument(
                        "term_count exceeds bitstream capacity",
                    ));
                }
            }
            Codec::VarlenZigzag => {
                if term_count > body.len() {
                    return Err(KernelError::InvalidArgument(
                        "term_count exceeds varlen_zigzag payload length",
                    ));
                }
            }
        }
        Ok(Self {
            codec,
            remaining: term_count,
            read: 0,
            bits: BitReader::new(body),
            pos: 0,
        })
    }

    /// The number of terms not yet decoded.
    pub fn remaining(&self) -> usize {
        self.remaining
    }

    /// Appends the next `max` terms to `out`, or all the remaining ones if fewer.
    pub fn decode_into(&mut self, out: &mut Vec<Int>, max: usize) -> Result<(), KernelError> {
        for _ in 0..max.min(self.remaining) {
            let term = self.next_term()?;
            out.push(term);
        }
        Ok(())
    }

    fn next_term(&mut self) -> Result<Int, KernelError> {
        let term = match self.codec {
            Codec::EliasGammaLuroth => self.bits.read_elias_gamma()? + &Int::ONE,
            Codec::EliasGammaCf => {
                let v = self.bits.read_elias_gamma()?;
                if self.read == 0 {
                    zigzag_decode(&(v - &Int::ONE))
                } else {
                    v
                }
            }
            Codec::VarlenZigzag => self.next_varlen()?,
        };
        self.read += 1;
        self.remaining -= 1;
        Ok(term)
    }

    fn next_varlen(&mut self) -> Result<Int, KernelError> {
        let body = self.bits.data;
        if self.pos >= body.len() {
            return Err(KernelError::InvalidArgument("truncated varlen_zigzag body"));
        }
        let tag = body[self.pos];
        self.pos += 1;
        let z = if tag < 240 {
            Int::from(u64::from(tag))
        } else {
            let n = if tag < 255 {
                (tag - 239) as usize
            } else {
                let len = read_uleb128(body, &mut self.pos)?;
                if len < 16 {
                    return Err(KernelError::InvalidArgument(
                        "non-canonical LEB128 length (< 16) in varlen_zigzag payload",
                    ));
                }
                len
            };
            if n > body.len() - self.pos {
                return Err(KernelError::InvalidArgument(
                    "truncated varlen_zigzag integer payload",
                ));
            }
            let slice = &body[self.pos..self.pos + n];
            if slice[n - 1] == 0 {
                return Err(KernelError::InvalidArgument(
                    "non-canonical leading zero byte in varlen_zigzag payload",
                ));
            }
            if n == 1 && slice[0] < 240 {
                return Err(KernelError::InvalidArgument(
                    "non-canonical 1-byte varlen_zigzag encoding for value < 240",
                ));
            }
            self.pos += n;
            Int::from_sign_magnitude_le(false, slice)
        };
        Ok(zigzag_decode(&z))
    }

    /// Checks the end of the body once every term is decoded: zero padding bits in the
    /// last byte of the Elias-gamma codecs, and no byte left over. Refuses, with
    /// `InvalidArgument`, a decoder with terms left.
    pub fn finish(self) -> Result<(), KernelError> {
        if self.remaining != 0 {
            return Err(KernelError::InvalidArgument(
                "terms left undecoded in .ceexp body",
            ));
        }
        match self.codec {
            Codec::EliasGammaLuroth | Codec::EliasGammaCf => self.bits.finish(),
            Codec::VarlenZigzag => {
                if self.pos != self.bits.data.len() {
                    return Err(KernelError::InvalidArgument(
                        "trailing unconsumed bytes in varlen_zigzag body",
                    ));
                }
                Ok(())
            }
        }
    }
}

/// Decode `term_count` exact integers from a `.ceexp` v3 body using `codec`.
pub fn decode_terms(body: &[u8], term_count: usize, codec: Codec) -> Result<Vec<Int>, KernelError> {
    const MAX_PREALLOC: usize = 4096;
    let mut decoder = TermDecoder::new(body, term_count, codec)?;
    let mut out = Vec::with_capacity(term_count.min(MAX_PREALLOC));
    decoder.decode_into(&mut out, term_count)?;
    decoder.finish()?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_luroth_and_cf_and_varlen() {
        let luroth: Vec<Int> = vec![2, 3, 2, 5, 2, 2, 17, 1024, 999999]
            .into_iter()
            .map(Int::from)
            .collect();
        let enc = encode_terms(&luroth, Codec::EliasGammaLuroth).unwrap();
        let dec = decode_terms(&enc, luroth.len(), Codec::EliasGammaLuroth).unwrap();
        assert_eq!(dec, luroth);

        let cf: Vec<Int> = vec![-3i64, 1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8]
            .into_iter()
            .map(Int::from)
            .collect();
        let enc_cf = encode_terms(&cf, Codec::EliasGammaCf).unwrap();
        let dec_cf = decode_terms(&enc_cf, cf.len(), Codec::EliasGammaCf).unwrap();
        assert_eq!(dec_cf, cf);

        // Include >256-bit signed integers in varlen_zigzag and elias_gamma.
        let huge = Int::from(1u64).checked_shl(300).unwrap() + Int::from(123456789u64);
        let neg_huge = -&huge;
        let mixed = vec![
            Int::from(0u64),
            Int::from(-1i64),
            Int::from(1u64),
            Int::from(119u64),
            Int::from(-120i64),
            Int::from(120u64),
            huge.clone(),
            neg_huge,
        ];
        let enc_v = encode_terms(&mixed, Codec::VarlenZigzag).unwrap();
        let dec_v = decode_terms(&enc_v, mixed.len(), Codec::VarlenZigzag).unwrap();
        assert_eq!(dec_v, mixed);

        // Huge term in Elias-gamma Lüroth too.
        let big_luroth = vec![Int::from(2u64), huge];
        let enc_bl = encode_terms(&big_luroth, Codec::EliasGammaLuroth).unwrap();
        let dec_bl = decode_terms(&enc_bl, big_luroth.len(), Codec::EliasGammaLuroth).unwrap();
        assert_eq!(dec_bl, big_luroth);
    }

    #[test]
    fn empty_and_error_cases() {
        for codec in [
            Codec::EliasGammaLuroth,
            Codec::EliasGammaCf,
            Codec::VarlenZigzag,
        ] {
            let enc = encode_terms(&[], codec).unwrap();
            assert!(enc.is_empty());
            assert_eq!(decode_terms(&enc, 0, codec).unwrap(), Vec::<Int>::new());
        }
        assert!(encode_terms(&[Int::from(1u64)], Codec::EliasGammaLuroth).is_err());
        assert!(encode_terms(&[Int::from(0u64), Int::from(0u64)], Codec::EliasGammaCf).is_err());
        // Non-zero padding bit must be rejected.
        let enc = encode_terms(&[Int::from(2u64)], Codec::EliasGammaLuroth).unwrap();
        assert_eq!(enc, vec![0b1000_0000]);
        assert!(decode_terms(&[0b1000_0001], 1, Codec::EliasGammaLuroth).is_err());

        // Huge term_count on empty/short body must return Err without panicking on OOM.
        for codec in [
            Codec::EliasGammaLuroth,
            Codec::EliasGammaCf,
            Codec::VarlenZigzag,
        ] {
            assert!(decode_terms(&[], usize::MAX, codec).is_err());
            assert!(decode_terms(&[0u8; 4], usize::MAX, codec).is_err());
        }

        // Extreme LEB128 length (usize::MAX) in varlen_zigzag must return Err, never panic on `pos + n`.
        let huge_leb = [
            255u8, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x01,
        ];
        assert!(decode_terms(&huge_leb, 1, Codec::VarlenZigzag).is_err());
        let overflow_leb = [
            255u8, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x02,
        ];
        assert!(decode_terms(&overflow_leb, 1, Codec::VarlenZigzag).is_err());
    }

    #[test]
    fn streaming_matches_one_shot_in_every_run_length() {
        let huge = Int::from(1u64).checked_shl(300).unwrap() + Int::from(7u64);
        let luroth: Vec<Int> = [2u64, 3, 2, 5, 2, 2, 17, 1024, 999_999, 2]
            .into_iter()
            .map(Int::from)
            .chain([huge.clone()])
            .collect();
        let cf: Vec<Int> = [-3i64, 1, 2, 1, 1, 4, 1, 1, 6, 1, 257]
            .into_iter()
            .map(Int::from)
            .chain([huge.clone()])
            .collect();
        let varlen: Vec<Int> = [0i64, -1, 1, 119, -120, 120, i64::MIN, i64::MAX]
            .into_iter()
            .map(Int::from)
            .chain([huge.clone(), -&huge])
            .collect();
        for (codec, terms) in [
            (Codec::EliasGammaLuroth, &luroth),
            (Codec::EliasGammaCf, &cf),
            (Codec::VarlenZigzag, &varlen),
        ] {
            let body = encode_terms(terms, codec).unwrap();
            let mut encoder = TermEncoder::new(codec);
            for t in terms.iter() {
                encoder.push(t).unwrap();
            }
            assert_eq!(encoder.finish(), body, "{codec:?}");
            for run in [1, 2, 3, 7, terms.len(), terms.len() + 5] {
                let mut decoder = TermDecoder::new(&body, terms.len(), codec).unwrap();
                let mut out = Vec::new();
                while decoder.remaining() > 0 {
                    let before = out.len();
                    decoder.decode_into(&mut out, run).unwrap();
                    assert_eq!(out.len() - before, run.min(terms.len() - before));
                }
                assert_eq!(&out, terms, "{codec:?} in runs of {run}");
                decoder.finish().unwrap();
            }
            // A decoder with terms left, and a body with a byte left, are refused at the end.
            let mut decoder = TermDecoder::new(&body, terms.len(), codec).unwrap();
            decoder
                .decode_into(&mut Vec::new(), terms.len() - 1)
                .unwrap();
            assert_eq!(decoder.remaining(), 1);
            assert!(decoder.finish().is_err());
            let mut longer = body.clone();
            longer.push(0);
            let mut decoder = TermDecoder::new(&longer, terms.len(), codec).unwrap();
            decoder.decode_into(&mut Vec::new(), usize::MAX).unwrap();
            assert!(decoder.finish().is_err(), "{codec:?}");
        }
        // The encoder refuses what encode_terms refuses: a Lüroth term below 2, a later CF
        // term below 1; a first CF term may be any integer.
        let mut luroth_encoder = TermEncoder::new(Codec::EliasGammaLuroth);
        assert!(luroth_encoder.push(&Int::from(1u64)).is_err());
        let mut cf_encoder = TermEncoder::new(Codec::EliasGammaCf);
        cf_encoder.push(&Int::from(0u64)).unwrap();
        assert!(cf_encoder.push(&Int::from(0u64)).is_err());
        // A body too short for its term count is refused before any term is read.
        assert!(TermDecoder::new(&[0xff], 9, Codec::EliasGammaCf).is_err());
        assert!(TermDecoder::new(&[0x00, 0x00], 3, Codec::VarlenZigzag).is_err());
    }

    #[test]
    fn uleb128_exact_word_boundary_and_overflow_rejection() {
        // Encode usize::MAX directly and confirm read_uleb128 recovers it exactly.
        let mut max_enc = Vec::new();
        write_uleb128(&mut max_enc, usize::MAX);
        let mut pos = 0usize;
        assert_eq!(read_uleb128(&max_enc, &mut pos), Ok(usize::MAX));
        assert_eq!(pos, max_enc.len());

        // Increment top byte of usize::MAX encoding to represent usize::MAX + 1 (portable 32/64-bit):
        // must fail specifically with "LEB128 length overflow" (kills removing high-byte check).
        let mut over_enc = max_enc.clone();
        *over_enc.last_mut().unwrap() += 1;
        let mut pos2 = 0usize;
        assert_eq!(
            read_uleb128(&over_enc, &mut pos2),
            Err(KernelError::InvalidArgument("LEB128 length overflow"))
        );

        let too_long = [0x80u8; 16];
        let mut pos3 = 0usize;
        assert_eq!(
            read_uleb128(&too_long, &mut pos3),
            Err(KernelError::InvalidArgument("LEB128 length overflow"))
        );

        // Non-canonical LEB128 with trailing zero continuation byte (e.g. 0x81 0x00 for 1).
        let mut pos4 = 0usize;
        assert_eq!(
            read_uleb128(&[0x81u8, 0x00], &mut pos4),
            Err(KernelError::InvalidArgument("non-canonical LEB128 length"))
        );
    }

    #[test]
    fn golden_parity_with_python_all_three_codecs_and_canonical_rejection() {
        // Shared bit-exact golden vectors verified identically in tests/test_ceexp_binary.py.
        let v_luroth: Vec<Int> = [2u64, 3, 2, 5, 17, 1024]
            .into_iter()
            .map(Int::from)
            .collect();
        let expected_luroth = [0xa9u8, 0x02, 0x00, 0x0f, 0xfc];
        let enc_l = encode_terms(&v_luroth, Codec::EliasGammaLuroth).unwrap();
        assert_eq!(enc_l, expected_luroth);
        assert_eq!(
            decode_terms(&enc_l, v_luroth.len(), Codec::EliasGammaLuroth).unwrap(),
            v_luroth
        );

        let v_cf: Vec<Int> = [-3i64, 1, 2, 1, 1, 4, 257]
            .into_iter()
            .map(Int::from)
            .collect();
        let expected_cf = [0x35u8, 0x64, 0x00, 0x80, 0x80];
        let enc_cf = encode_terms(&v_cf, Codec::EliasGammaCf).unwrap();
        assert_eq!(enc_cf, expected_cf);
        assert_eq!(
            decode_terms(&enc_cf, v_cf.len(), Codec::EliasGammaCf).unwrap(),
            v_cf
        );

        // 14-byte, 15-byte, and 16-byte zigzag boundaries (plus negative 15-byte boundary).
        let b14 = Int::from(1u64).checked_shl(103).unwrap();
        let b15 = Int::from(1u64).checked_shl(111).unwrap();
        let b16 = Int::from(1u64).checked_shl(119).unwrap();
        let neg_b16 = -&b16;
        let v_varlen = vec![
            Int::from(0i64),
            Int::from(-1i64),
            Int::from(1i64),
            Int::from(119i64),
            Int::from(-120i64),
            Int::from(120i64),
            b14,
            b15,
            b16,
            neg_b16,
        ];
        let mut expected_varlen: Vec<u8> = vec![0x00, 0x01, 0x02, 0xee, 0xef, 0xf0, 0xf0];
        // 14 bytes (tag 253 = 0xfd): 13 zeros + 0x01
        expected_varlen.push(0xfd);
        expected_varlen.extend_from_slice(&[0u8; 13]);
        expected_varlen.push(0x01);
        // 15 bytes (tag 254 = 0xfe): 14 zeros + 0x01
        expected_varlen.push(0xfe);
        expected_varlen.extend_from_slice(&[0u8; 14]);
        expected_varlen.push(0x01);
        // 16 bytes (tag 255 = 0xff, uleb128 0x10): 15 zeros + 0x01
        expected_varlen.extend_from_slice(&[0xff, 0x10]);
        expected_varlen.extend_from_slice(&[0u8; 15]);
        expected_varlen.push(0x01);
        // -(1<<119) -> zigzag = 2^120 - 1 -> 15 bytes of 0xff (tag 254 = 0xfe)
        expected_varlen.push(0xfe);
        expected_varlen.extend_from_slice(&[0xffu8; 15]);

        let enc_v = encode_terms(&v_varlen, Codec::VarlenZigzag).unwrap();
        assert_eq!(enc_v, expected_varlen);
        assert_eq!(
            decode_terms(&enc_v, v_varlen.len(), Codec::VarlenZigzag).unwrap(),
            v_varlen
        );

        // Non-canonical varlen_zigzag encodings of [5] (canonical is [0x0a]) must all be rejected.
        assert_eq!(
            decode_terms(&[0x0a], 1, Codec::VarlenZigzag).unwrap(),
            vec![Int::from(5i64)]
        );
        for non_canonical in [
            &[0xf0u8, 0x0a][..],           // 1-byte payload for z=10 < 240
            &[0xff, 0x01, 0x0a][..],       // LEB128 for length 1 < 16
            &[0xff, 0x81, 0x00, 0x0a][..], // non-canonical LEB128 + length < 16
            &[0xf1, 0x0a, 0x00][..],       // leading zero MSB in 2-byte payload
        ] {
            assert!(
                decode_terms(non_canonical, 1, Codec::VarlenZigzag).is_err(),
                "expected non-canonical {non_canonical:02x?} to be rejected"
            );
        }
        // Non-canonical 16-byte payload with trailing zero MSB must also be rejected.
        let mut bad16 = vec![0xffu8, 0x10];
        bad16.extend_from_slice(&[0x01u8; 15]);
        bad16.push(0x00);
        assert!(decode_terms(&bad16, 1, Codec::VarlenZigzag).is_err());

        // Trailing unconsumed bytes must be rejected across all three codecs.
        let mut l_trail = enc_l.clone();
        l_trail.push(0x00);
        assert!(decode_terms(&l_trail, v_luroth.len(), Codec::EliasGammaLuroth).is_err());
        let mut cf_trail = enc_cf.clone();
        cf_trail.push(0x00);
        assert!(decode_terms(&cf_trail, v_cf.len(), Codec::EliasGammaCf).is_err());
        let mut v_trail = enc_v.clone();
        v_trail.push(0x00);
        assert!(decode_terms(&v_trail, v_varlen.len(), Codec::VarlenZigzag).is_err());
    }
}
