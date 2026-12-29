///|
/// Strict, fail-closed pure-MoonBit text decoder supporting:
/// - UTF-8 (with or without UTF-8 BOM `EF BB BF`)
/// - UTF-16 LE with BOM (`FF FE`)
/// - UTF-16 BE with BOM (`FE FF`)
///
/// Enforces `MAX_INPUT_BYTES` (16 MiB) and rejects invalid/overlong UTF-8,
/// surrogate code points in UTF-8, lone surrogates or truncated odd-length
/// UTF-16 streams, and embedded NUL (`U+0000`) characters.
pub fn decode_strict_text_bytes(raw : Bytes) -> Result[String, PysalError] {
  let len = raw.length()
  if len > MAX_INPUT_BYTES {
    return Err(InputTooLarge(len, MAX_INPUT_BYTES))
  }
  if len == 0 {
    return Ok("")
  }
  // Check UTF-16 BOMs first (must have at least 2 bytes)
  if len >= 2 {
    let b0 = raw[0].to_int()
    let b1 = raw[1].to_int()
    if b0 == 0xFF && b1 == 0xFE {
      return decode_utf16_bytes(raw, 2, true)
    }
    if b0 == 0xFE && b1 == 0xFF {
      return decode_utf16_bytes(raw, 2, false)
    }
  }
  // Check optional UTF-8 BOM
  let mut start = 0
  if len >= 3 &&
    raw[0].to_int() == 0xEF &&
    raw[1].to_int() == 0xBB &&
    raw[2].to_int() == 0xBF {
    start = 3
  }
  decode_utf8_bytes(raw, start)
}

///|
fn decode_utf16_bytes(
  raw : Bytes,
  start : Int32,
  little_endian : Bool,
) -> Result[String, PysalError] {
  let len = raw.length()
  let payload_len = len - start
  if payload_len % 2 != 0 {
    return Err(
      EncodingError(
        "truncated odd-length UTF-16 payload (" +
        payload_len.to_string() +
        " bytes)",
      ),
    )
  }
  let buf = StringBuilder(capacity=payload_len)
  let mut i = start
  while i < len {
    let b0 = raw[i].to_int()
    let b1 = raw[i + 1].to_int()
    let unit = if little_endian { b0 | (b1 << 8) } else { (b0 << 8) | b1 }
    if unit == 0 {
      return Err(
        EncodingError(
          "embedded NUL (U+0000) found in UTF-16 stream at byte offset " +
          i.to_string(),
        ),
      )
    }
    if unit >= 0xD800 && unit <= 0xDBFF {
      // High surrogate must be followed by low surrogate
      if i + 3 >= len {
        return Err(
          EncodingError(
            "dangling UTF-16 high surrogate at byte offset " + i.to_string(),
          ),
        )
      }
      let nb0 = raw[i + 2].to_int()
      let nb1 = raw[i + 3].to_int()
      let low = if little_endian { nb0 | (nb1 << 8) } else { (nb0 << 8) | nb1 }
      if low < 0xDC00 || low > 0xDFFF {
        return Err(
          EncodingError(
            "invalid UTF-16 surrogate pair at byte offset " + i.to_string(),
          ),
        )
      }
      let cp = 0x10000 + ((unit - 0xD800) << 10) + (low - 0xDC00)
      match Int32::to_char(cp) {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError(
              "invalid Unicode scalar value decoded from UTF-16 at byte offset " +
              i.to_string(),
            ),
          )
      }
      i = i + 4
    } else if unit >= 0xDC00 && unit <= 0xDFFF {
      return Err(
        EncodingError(
          "unexpected lone UTF-16 low surrogate at byte offset " + i.to_string(),
        ),
      )
    } else {
      match Int32::to_char(unit) {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError(
              "invalid UTF-16 code unit at byte offset " + i.to_string(),
            ),
          )
      }
      i = i + 2
    }
  }
  Ok(buf.to_string())
}

///|
fn decode_utf8_bytes(raw : Bytes, start : Int32) -> Result[String, PysalError] {
  let len = raw.length()
  let buf = StringBuilder(capacity=len - start)
  let mut i = start
  while i < len {
    let b0 = raw[i].to_int()
    if b0 == 0 {
      return Err(
        EncodingError(
          "embedded NUL byte (0x00) found in UTF-8 stream at byte offset " +
          i.to_string(),
        ),
      )
    }
    if b0 <= 0x7F {
      match Int32::to_char(b0) {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError("invalid ASCII byte at offset " + i.to_string()),
          )
      }
      i = i + 1
    } else if b0 >= 0xC2 && b0 <= 0xDF {
      if i + 1 >= len {
        return Err(
          EncodingError(
            "truncated 2-byte UTF-8 sequence at byte offset " + i.to_string(),
          ),
        )
      }
      let b1 = raw[i + 1].to_int()
      if (b1 & 0xC0) != 0x80 {
        return Err(
          EncodingError(
            "invalid UTF-8 continuation byte at offset " + (i + 1).to_string(),
          ),
        )
      }
      let cp = ((b0 & 0x1F) << 6) | (b1 & 0x3F)
      match Int32::to_char(cp) {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError(
              "invalid 2-byte UTF-8 scalar at offset " + i.to_string(),
            ),
          )
      }
      i = i + 2
    } else if b0 >= 0xE0 && b0 <= 0xEF {
      if i + 2 >= len {
        return Err(
          EncodingError(
            "truncated 3-byte UTF-8 sequence at byte offset " + i.to_string(),
          ),
        )
      }
      let b1 = raw[i + 1].to_int()
      let b2 = raw[i + 2].to_int()
      if (b1 & 0xC0) != 0x80 || (b2 & 0xC0) != 0x80 {
        return Err(
          EncodingError(
            "invalid 3-byte UTF-8 continuation at offset " + i.to_string(),
          ),
        )
      }
      // Reject overlong encodings (E0 80..9F) and UTF-16 surrogates (ED A0..BF)
      if b0 == 0xE0 && b1 < 0xA0 {
        return Err(
          EncodingError(
            "overlong 3-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      if b0 == 0xED && b1 >= 0xA0 {
        return Err(
          EncodingError(
            "UTF-16 surrogate code point encoded in UTF-8 at offset " +
            i.to_string(),
          ),
        )
      }
      let cp = ((b0 & 0x0F) << 12) | ((b1 & 0x3F) << 6) | (b2 & 0x3F)
      match Int32::to_char(cp) {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError(
              "invalid 3-byte UTF-8 scalar at offset " + i.to_string(),
            ),
          )
      }
      i = i + 3
    } else if b0 >= 0xF0 && b0 <= 0xF4 {
      if i + 3 >= len {
        return Err(
          EncodingError(
            "truncated 4-byte UTF-8 sequence at byte offset " + i.to_string(),
          ),
        )
      }
      let b1 = raw[i + 1].to_int()
      let b2 = raw[i + 2].to_int()
      let b3 = raw[i + 3].to_int()
      if (b1 & 0xC0) != 0x80 || (b2 & 0xC0) != 0x80 || (b3 & 0xC0) != 0x80 {
        return Err(
          EncodingError(
            "invalid 4-byte UTF-8 continuation at offset " + i.to_string(),
          ),
        )
      }
      if b0 == 0xF0 && b1 < 0x90 {
        return Err(
          EncodingError(
            "overlong 4-byte UTF-8 sequence at offset " + i.to_string(),
          ),
        )
      }
      if b0 == 0xF4 && b1 > 0x8F {
        return Err(
          EncodingError(
            "UTF-8 code point > U+10FFFF at offset " + i.to_string(),
          ),
        )
      }
      let cp = ((b0 & 0x07) << 18) |
        ((b1 & 0x3F) << 12) |
        ((b2 & 0x3F) << 6) |
        (b3 & 0x3F)
      match Int32::to_char(cp) {
        Some(ch) => buf.write_char(ch)
        None =>
          return Err(
            EncodingError(
              "invalid 4-byte UTF-8 scalar at offset " + i.to_string(),
            ),
          )
      }
      i = i + 4
    } else {
      return Err(
        EncodingError(
          "invalid UTF-8 leading byte 0x" +
          hex_byte(b0) +
          " at offset " +
          i.to_string(),
        ),
      )
    }
  }
  Ok(buf.to_string())
}

///|
fn hex_byte(v : Int32) -> String {
  let digits : Array[Char] = [
    '0', '1', '2', '3', '4', '5', '6', '7', '8', '9', 'A', 'B', 'C', 'D', 'E', 'F',
  ]
  let hi = (v >> 4) & 0xF
  let lo = v & 0xF
  let buf = StringBuilder(capacity=2)
  buf.write_char(digits[hi])
  buf.write_char(digits[lo])
  buf.to_string()
}
