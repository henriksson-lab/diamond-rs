use super::consts::MAX_SHAPES;
use super::reduction::Reduction;
use super::shape::Shape;

#[derive(Clone, Debug)]
pub struct ShapeConfig {
    shapes: [Shape; MAX_SHAPES],
    n: usize,
}

impl Default for ShapeConfig {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeConfig {
    pub fn new() -> Self {
        Self {
            shapes: [Shape::default(); MAX_SHAPES],
            n: 0,
        }
    }

    pub fn from_codes(codes: &[String], count: u32, reduction: &Reduction) -> Result<Self, String> {
        Self::from_codes_impl(codes, count, reduction)
    }
    pub fn from_codes_bytes(
        codes: &[Vec<u8>],
        count: u32,
        reduction: &Reduction,
    ) -> Result<Self, String> {
        Self::from_codes_impl(codes, count, reduction)
    }
    fn from_codes_impl<T: AsRef<[u8]>>(
        codes: &[T],
        count: u32,
        reduction: &Reduction,
    ) -> Result<Self, String> {
        let mut cfg = Self::new();
        let max_shapes = if count == 0 {
            codes.len()
        } else {
            (count as usize).min(codes.len())
        };

        if max_shapes > cfg.shapes.len() {
            // The source writes past its fixed shape array (SIGABRT).
            return Err(format!(
                "Too many seed shapes (the maximum is {}).",
                cfg.shapes.len()
            ));
        }
        for (i, code) in codes.iter().take(max_shapes).enumerate() {
            validate_shape_code(code.as_ref())?;
            cfg.shapes[cfg.n] = Shape::from_code_bytes(code.as_ref(), reduction);
            if cfg.shapes[cfg.n].weight != cfg.shapes[0].weight {
                return Err("Seed shape weight has to be uniform.".to_string());
            }
            cfg.n += 1;
            assert_eq!(cfg.n, i + 1);
        }

        Ok(cfg)
    }

    pub fn count(&self) -> i32 {
        self.n as i32
    }

    pub fn get(&self, i: usize) -> &Shape {
        &self.shapes[i]
    }

    pub fn patterns(&self, begin: u32, end: u32) -> Vec<u32> {
        let mut v = Vec::new();
        for i in begin..end {
            v.push(self.shapes[i as usize].mask);
        }
        v
    }
}

impl std::ops::Index<usize> for ShapeConfig {
    type Output = Shape;

    fn index(&self, index: usize) -> &Self::Output {
        self.get(index)
    }
}

impl std::fmt::Display for ShapeConfig {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        for i in 0..self.n {
            write!(f, "{}", self.shapes[i])?;
            if i < self.n - 1 {
                write!(f, ",")?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_shape_config_default() {
        let cfg = ShapeConfig::new();
        assert_eq!(cfg.count(), 0);
        assert_eq!(format!("{}", cfg), "");
    }

    #[test]
    fn test_shape_config_from_codes_count_display_and_patterns() {
        let reduction = Reduction::default_reduction();
        let codes = vec!["111".to_string(), "1011".to_string(), "1101".to_string()];
        let cfg = ShapeConfig::from_codes(&codes, 2, &reduction).unwrap();
        assert_eq!(cfg.count(), 2);
        assert_eq!(format!("{}", cfg), "111,1011");
        assert_eq!(cfg[0].weight, 3);
        assert_eq!(cfg.patterns(0, 2), vec![0b111, 0b1101]);
    }

    #[test]
    fn test_left_most_shape_check_rejects_trailing_zero_accepts_leading_zero() {
        let reduction = Reduction::default_reduction();
        for code in ["110110", "1101100000", "0110110"] {
            // The shape itself is valid (it works without the left-most filter).
            assert!(ShapeConfig::from_codes(&[code.to_string()], 0, &reduction).is_ok());
            let err = check_shape_codes_for_left_most(&[code.to_string()], 0).unwrap_err();
            assert_eq!(
                err,
                format!("Invalid shape mask '{code}': the last position must be 1.")
            );
        }
        assert!(check_shape_codes_for_left_most(&["011011".to_string()], 0).is_ok());
        // Only the shapes selected by --shapes are used.
        let codes = ["111".to_string(), "110".to_string()];
        assert!(check_shape_codes_for_left_most(&codes, 1).is_ok());
        assert!(check_shape_codes_for_left_most(&codes, 0).is_err());
        let cfg = ShapeConfig::from_codes(&["011011".to_string()], 0, &reduction).unwrap();
        assert_eq!(cfg[0].weight, 4);
    }

    #[test]
    fn test_shape_config_rejects_nonuniform_weight() {
        let reduction = Reduction::default_reduction();
        let codes = vec!["111".to_string(), "101".to_string()];
        let err = ShapeConfig::from_codes(&codes, 0, &reduction).unwrap_err();
        assert_eq!(err, "Seed shape weight has to be uniform.");
    }
}

/// Reject shape masks the source accepted and then crashed on: masks longer
/// than the pattern-matcher table (out-of-bounds write), masks without any
/// '1' (clz(0) and positions_[-1]), and characters other than '0'/'1'
/// (e.g. a comma-joined list read as one huge shape).
fn validate_shape_code(code: &[u8]) -> Result<(), String> {
    let code = crate::util::sequence::c_string_bytes(code);
    let shown = String::from_utf8_lossy(code);
    if code.iter().any(|&c| c != b'0' && c != b'1') {
        return Err(format!("Invalid shape mask '{shown}': only the characters 0 and 1 are allowed."));
    }
    if code.len() > crate::util::algo::MAX_SHAPE_LEN {
        return Err(format!(
            "Invalid shape mask '{shown}': the maximum length is {}.",
            crate::util::algo::MAX_SHAPE_LEN
        ));
    }
    if !code.contains(&b'1') {
        return Err(format!("Invalid shape mask '{shown}': at least one position must be 1."));
    }
    Ok(())
}

/// A trailing '0' makes the stage-2 left-most filter count every seed hit as
/// its own earlier occurrence (`len_left = window_left + seed_len - 1`
/// assumes the last position is a '1'), so the source silently reports
/// nothing (UPSTREAM_BUGS.md DIAMOND-B121). Such masks work in the modes that
/// skip that filter (minimizer/sketch, linearized stage 1), so this check is
/// applied only where the filter runs (`left_most_filter_active`). Leading
/// zeros only shift the seed and work everywhere.
pub fn check_shape_codes_for_left_most<T: AsRef<[u8]>>(
    codes: &[T],
    count: u32,
) -> Result<(), String> {
    let used = if count == 0 {
        codes.len()
    } else {
        (count as usize).min(codes.len())
    };
    for code in codes.iter().take(used) {
        let code = crate::util::sequence::c_string_bytes(code.as_ref());
        if code.last() == Some(&b'0') {
            return Err(format!(
                "Invalid shape mask '{}': the last position must be 1.",
                String::from_utf8_lossy(code)
            ));
        }
    }
    Ok(())
}
