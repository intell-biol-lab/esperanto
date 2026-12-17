//! Descriptive statistics. Never infer biological replication from reads.
#[derive(Default, Clone, Copy)]
pub(super) struct Group {
    pub ready: usize,
    pub informative: usize,
    excess: f64,
    numerator: f64,
    denominator: f64,
}
impl Group {
    pub fn add(&mut self, c: [u64; 4], min_depth: u64) {
        let n = c.iter().sum::<u64>();
        if n < min_depth {
            return;
        }
        self.ready += 1;
        let [r, y, x, b] = c.map(|v| v as f64);
        self.excess += excess(c).unwrap();
        self.numerator += r * b / n as f64;
        self.denominator += x * y / n as f64;
        if r * b + x * y > 0. {
            self.informative += 1;
        }
    }
    pub fn mean(self, total: usize) -> Option<f64> {
        (self.ready == total && total > 0).then(|| self.excess / total as f64)
    }
    pub fn odds(self, total: usize) -> Option<f64> {
        (self.ready == total && self.denominator > 0.).then(|| self.numerator / self.denominator)
    }
}
pub(super) fn number(x: Option<f64>) -> String {
    x.map(|v| format!("{v:.10}")).unwrap_or_else(|| "NA".into())
}
pub(super) fn ratio(a: u64, b: u64) -> Option<f64> {
    (b > 0).then(|| a as f64 / b as f64)
}
pub(super) fn expected(c: [u64; 4]) -> Option<f64> {
    let [_, y, x, b] = c;
    ratio(x + b, c.iter().sum()).map(|p| p * (y + b) as f64)
}
pub(super) fn excess(c: [u64; 4]) -> Option<f64> {
    let n = c.iter().sum::<u64>();
    let [r, y, x, b] = c.map(i128::from);
    (n > 0).then(|| 10000. * (r * b - x * y) as f64 / (n as f64).powi(2))
}
pub(super) fn wilson(k: u64, n: u64) -> (Option<f64>, Option<f64>) {
    let Some(p) = ratio(k, n) else {
        return (None, None);
    };
    let z = 1.959963984540054;
    let n = n as f64;
    let center = p * n + z * z / 2.;
    let width = z * (n * p * (1. - p) + z * z / 4.).sqrt();
    (
        Some(((center - width) / (n + z * z)).max(0.)),
        Some(((center + width) / (n + z * z)).min(1.)),
    )
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stratifies_by_library_without_pooling() {
        let mut a = Group::default();
        a.add([1, 1, 1, 1], 4);
        a.add([81, 9, 9, 1], 4);
        assert_eq!(a.odds(2), Some(1.));
        assert_eq!(a.mean(2), Some(0.));
        assert_eq!(a.mean(3), None);
        let mut sparse = Group::default();
        sparse.add([8, 0, 0, 2], 1);
        assert_eq!(sparse.odds(1), None);
        assert_eq!(sparse.mean(1), Some(1600.));
        sparse.add([1, 0, 0, 0], 2);
        assert_eq!(sparse.mean(2), None);
    }
    #[test]
    fn zero_coverage_and_zero_alt_are_different() {
        assert_eq!(wilson(0, 0), (None, None));
        let (lo, hi) = wilson(0, 20);
        assert!(lo.unwrap() < 1e-8 && (hi.unwrap() - 0.161125).abs() < 1e-5);
        assert_eq!(expected([0; 4]), None);
        assert_eq!(excess([20, 0, 0, 0]), Some(0.));
        assert_eq!(excess([0, 10, 10, 0]), Some(-2500.));
    }
}
