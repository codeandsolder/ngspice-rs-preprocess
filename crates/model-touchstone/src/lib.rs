//! Bounded, typed Touchstone 1.0/1.1/2.0/2.1 ASCII codec.
//!
//! Matrices are row-major in their declared single-ended or mixed-mode basis.
//! Network realization, interpolation and circuit stamping belong to the caller.
//! Format reference: <https://ibis.org/touchstone_ver2.1/touchstone_ver2_1.pdf>.
//! Adapted from the BSD-3-Clause solver codec, revision ed05876.
//! Copyright (c) 2026 Jan Równicki / codeandsolder.

/// One rectangular complex coefficient.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex {
    /// Real component.
    pub re: f64,
    /// Imaginary component.
    pub im: f64,
}
impl Complex {
    /// The exact zero coefficient.
    pub const ZERO: Self = Self::new(0., 0.);
    /// Construct from rectangular components.
    #[must_use = "constructs a coefficient"]
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    /// Construct a purely real coefficient.
    #[must_use = "constructs a coefficient"]
    pub const fn real(re: f64) -> Self {
        Self::new(re, 0.)
    }
    /// Whether both components are finite.
    #[must_use = "reports coefficient validity"]
    pub const fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }
    /// Magnitude of the coefficient.
    #[must_use = "computes the magnitude"]
    pub fn magnitude(self) -> f64 {
        self.re.hypot(self.im)
    }
    /// Phase in radians.
    #[must_use = "computes the phase"]
    pub fn phase(self) -> f64 {
        self.im.atan2(self.re)
    }
}

/// A diagnostic from Touchstone import, validation or export.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct TouchstoneError {
    /// Source name, or the stage of processing.
    pub path: String,
    /// One-based source line; zero when not tied to a physical line.
    pub line: usize,
    /// Diagnostic detail.
    pub message: String,
}
impl std::fmt::Display for TouchstoneError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Touchstone {}:{}: {}",
            self.path, self.line, self.message
        )
    }
}
impl std::error::Error for TouchstoneError {}
/// Result of a codec operation.
pub type TouchstoneResult<T> = Result<T, TouchstoneError>;

use std::fmt::Write as _;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// The supported official Touchstone file versions.
pub enum Version {
    /// Original single-reference, implicit-port file layout.
    V1_0,
    /// Single-ended format with per-port option-line references.
    V1_1,
    /// Keyworded specification with explicit port numbering.
    V2_0,
    /// Version 2.1 of the keyworded specification.
    V2_1,
}
impl Version {
    /// Whether bracketed v2 section headers are mandatory.
    #[must_use = "identifies the file grammar"]
    pub const fn modern(self) -> bool {
        matches!(self, Self::V2_0 | Self::V2_1)
    }
    const fn label(self) -> &'static str {
        match self {
            Self::V1_0 => "1.0",
            Self::V1_1 => "1.1",
            Self::V2_0 => "2.0",
            Self::V2_1 => "2.1",
        }
    }
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// The native N-port parameter matrix basis.
pub enum Parameter {
    /// Power-wave scattering coefficients.
    S,
    /// Admittance coefficients in siemens.
    Y,
    /// Impedance coefficients in ohms.
    Z,
    /// Two-port hybrid h parameters.
    H,
    /// Two-port inverse-hybrid g parameters.
    G,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// Encoding of each complex pair on disk.
pub enum Encoding {
    /// Real followed by imaginary component.
    Ri,
    /// Linear magnitude followed by phase in degrees.
    Ma,
    /// Decibel magnitude followed by phase in degrees.
    Db,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// Frequency unit used by the source file.
pub enum Unit {
    /// Hertz.
    Hz,
    /// Kilohertz.
    KHz,
    /// Megahertz.
    MHz,
    /// Gigahertz.
    GHz,
}
impl Unit {
    /// Multiplier converting this unit to hertz.
    #[must_use = "gives the frequency multiplier"]
    pub const fn scale(self) -> f64 {
        match self {
            Self::Hz => 1.,
            Self::KHz => 1e3,
            Self::MHz => 1e6,
            Self::GHz => 1e9,
        }
    }
    const fn label(self) -> &'static str {
        match self {
            Self::Hz => "Hz",
            Self::KHz => "kHz",
            Self::MHz => "MHz",
            Self::GHz => "GHz",
        }
    }
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// Storage layout of matrix entries in the file.
pub enum MatrixFormat {
    /// Every matrix coefficient.
    Full,
    /// Lower triangle including diagonal, symmetric by definition.
    Lower,
    /// Upper triangle including diagonal, symmetric by definition.
    Upper,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// Explicit order of S12 and S21 in a two-port record.
pub enum TwoPortOrder {
    /// Legacy 11,21,12,22 convention.
    N21BeforeN12,
    /// Row-major 11,12,21,22 convention.
    N12BeforeN21,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
/// One ordered axis in a mixed-mode Touchstone matrix.
pub enum MixedPort {
    /// Single-ended port index, zero-based in memory.
    Single(usize),
    /// Ordered positive and negative port indices for differential mode.
    Differential(usize, usize),
    /// Ordered positive and negative port indices for common mode.
    Common(usize, usize),
}
impl MixedPort {
    fn label(self) -> String {
        match self {
            Self::Single(p) => format!("S{}", p + 1),
            Self::Differential(a, b) => format!("D{},{}", a + 1, b + 1),
            Self::Common(a, b) => format!("C{},{}", a + 1, b + 1),
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
/// One frequency sample with all N² row-major complex coefficients.
pub struct NetworkPoint {
    /// Sample frequency in physical hertz.
    pub hz: f64,
    /// Response-row/stimulus-column matrix entries.
    pub matrix: Vec<Complex>,
}
#[derive(Clone, Debug, PartialEq)]
/// Two-port noise parameters; resistance is always physical ohms.
pub struct NoisePoint {
    /// Noise sample frequency in hertz.
    pub hz: f64,
    /// Minimum noise figure in decibels.
    pub min_figure_db: f64,
    /// Complex optimum source reflection coefficient.
    pub optimum_reflection: Complex,
    /// Effective noise resistance in ohms.
    pub resistance_ohms: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
/// Independent limits for bounded file import and export.
pub struct TouchstoneLimits {
    /// Maximum ASCII input byte count.
    pub source_bytes: usize,
    /// Maximum declared network port count.
    pub ports: usize,
    /// Maximum network or noise frequency samples.
    pub frequencies: usize,
    /// Maximum network matrix and numeric row storage.
    pub numeric_bytes: usize,
}
impl Default for TouchstoneLimits {
    fn default() -> Self {
        Self {
            source_bytes: 256 * 1024 * 1024,
            ports: 256,
            frequencies: 100_000,
            numeric_bytes: 256 * 1024 * 1024,
        }
    }
}
#[derive(Clone, Debug, PartialEq)]
/// Validated, versioned sampled N-port network with optional noise.
pub struct Touchstone {
    /// Source file language version.
    pub version: Version,
    /// Power-wave or voltage/current matrix parameter type.
    pub parameter: Parameter,
    /// Original complex-pair representation.
    pub encoding: Encoding,
    /// Original on-disk frequency unit.
    pub unit: Unit,
    /// Strictly positive real port references, in ohms.
    pub references: Vec<f64>,
    /// Full or symmetric-triangle layout for export.
    pub matrix_format: MatrixFormat,
    /// Recorded two-port permutation.
    pub two_port_order: TwoPortOrder,
    /// Mixed-mode descriptor list, if values are not single-ended.
    pub mixed_mode: Option<Vec<MixedPort>>,
    /// Monotonically increasing physical frequency samples.
    pub points: Vec<NetworkPoint>,
    /// Independent two-port noise frequency grid.
    pub noise: Vec<NoisePoint>,
    /// Preserved freeform v2 information-section lines.
    pub information: Vec<String>,
}
fn error(path: &str, line: usize, text: impl std::fmt::Display) -> TouchstoneError {
    TouchstoneError {
        path: path.to_owned(),
        line,
        message: text.to_string(),
    }
}
fn numeric(path: &str, line: usize, word: &str) -> TouchstoneResult<f64> {
    word.parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
        .ok_or_else(|| error(path, line, format!("invalid numeric token {word}")))
}
fn encoded_frequency(hz: f64, unit: Unit, previous: &mut Option<f64>) -> TouchstoneResult<f64> {
    let value = hz / unit.scale();
    let recovered = value * unit.scale();
    if !recovered.is_finite()
        || (hz > 0. && recovered == 0.)
        || previous.is_some_and(|last| recovered <= last)
    {
        return Err(error(
            "output",
            0,
            "frequency grid cannot be represented in requested units",
        ));
    }
    *previous = Some(recovered);
    Ok(value)
}
fn positive(path: &str, line: usize, word: &str) -> TouchstoneResult<f64> {
    let value = numeric(path, line, word)?;
    if value <= 0. {
        return Err(error(path, line, "reference must be positive"));
    }
    Ok(value)
}
fn count(path: &str, line: usize, word: &str, limit: usize) -> TouchstoneResult<usize> {
    word.parse::<usize>()
        .ok()
        .filter(|&n| n > 0 && n <= limit)
        .ok_or_else(|| error(path, line, format!("count must be in 1..={limit}")))
}
fn coordinates(n: usize, fmt: MatrixFormat, order: TwoPortOrder) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for row in 0..n {
        for col in 0..n {
            if fmt == MatrixFormat::Lower && col > row || fmt == MatrixFormat::Upper && col < row {
                continue;
            }
            if fmt == MatrixFormat::Full && n == 2 && order == TwoPortOrder::N21BeforeN12 {
                out.push((col, row));
            } else {
                out.push((row, col));
            }
        }
    }
    out
}
/// Version-1 normalization from dimensionless values to physical SI coefficients.
fn legacy_factor(parameter: Parameter, references: &[f64], row: usize, col: usize) -> f64 {
    let first = references[row].sqrt();
    let second = references[col].sqrt();
    match parameter {
        Parameter::S => 1.,
        Parameter::Y => 1. / first / second,
        Parameter::Z => first * second,
        Parameter::H => match (row, col) {
            (0, 0) => references[0],
            (1, 1) => 1. / references[1],
            _ => references[0].sqrt() / references[1].sqrt(),
        },
        Parameter::G => match (row, col) {
            (0, 0) => 1. / references[0],
            (1, 1) => references[1],
            _ => references[1].sqrt() / references[0].sqrt(),
        },
    }
}

fn complex_pair(
    path: &str,
    line: usize,
    a: f64,
    b: f64,
    encoding: Encoding,
) -> TouchstoneResult<Complex> {
    let result = match encoding {
        Encoding::Ri => Complex::new(a, b),
        Encoding::Ma | Encoding::Db => {
            let magnitude = if encoding == Encoding::Ma {
                a
            } else {
                10_f64.powf(a / 20.)
            };
            if magnitude < 0.
                || !magnitude.is_finite()
                || (encoding == Encoding::Db && magnitude == 0.)
            {
                return Err(error(path, line, "invalid magnitude"));
            }
            let angle = b.to_radians();
            Complex::new(magnitude * angle.cos(), magnitude * angle.sin())
        }
    };
    if !result.is_finite() {
        return Err(error(path, line, "non-finite complex coefficient"));
    }
    Ok(result)
}
fn mixed_axes(
    path: &str,
    line: usize,
    words: &[String],
    refs: &[f64],
) -> TouchstoneResult<Vec<MixedPort>> {
    let n = refs.len();
    if words.len() != n {
        return Err(error(
            path,
            line,
            "mixed-mode order must have N descriptors",
        ));
    }
    let mut descriptors = Vec::new();
    let mut singles = vec![false; n];
    let mut pairs = std::collections::BTreeMap::<(usize, usize), u8>::new();
    for word in words {
        let (letter, numbers) = word.split_at(1);
        let ids = numbers
            .split(',')
            .take(3)
            .map(|x| count(path, line, x, n).map(|v| v - 1))
            .collect::<TouchstoneResult<Vec<_>>>()?;
        let descriptor = match (letter.to_ascii_uppercase().as_str(), ids.as_slice()) {
            ("S", &[a]) if !singles[a] => {
                singles[a] = true;
                MixedPort::Single(a)
            }
            ("D" | "C", &[a, b]) if a != b && refs[a].to_bits() == refs[b].to_bits() => {
                let bit = if letter.eq_ignore_ascii_case("d") {
                    1
                } else {
                    2
                };
                let status = pairs.entry((a, b)).or_default();
                if *status & bit != 0 {
                    return Err(error(path, line, "duplicate mixed-mode descriptor"));
                }
                *status |= bit;
                if bit == 1 {
                    MixedPort::Differential(a, b)
                } else {
                    MixedPort::Common(a, b)
                }
            }
            _ => {
                return Err(error(
                    path,
                    line,
                    format!("invalid mixed-mode descriptor {word}"),
                ));
            }
        };
        descriptors.push(descriptor);
    }
    if pairs.values().any(|&m| m != 3) {
        return Err(error(path, line, "each D descriptor needs matching C"));
    }
    for (port, &is_single) in singles.iter().enumerate() {
        let occurrences = pairs
            .keys()
            .filter(|&&(a, b)| a == port || b == port)
            .count();
        if usize::from(is_single) + occurrences != 1 {
            return Err(error(
                path,
                line,
                "port occurs in multiple or no mixed-mode groups",
            ));
        }
    }
    Ok(descriptors)
}

/// Bounded output sink. Unlike formatting to a `String` and checking its
/// length afterward, no temporary or final encoded source can ever grow
/// beyond the specified byte budget. All `fmt::Write` calls are fallible.
struct BoundedText {
    bytes: String,
    limit: usize,
    exhausted: bool,
}

impl BoundedText {
    const fn new(limit: usize) -> Self {
        Self {
            bytes: String::new(),
            limit,
            exhausted: false,
        }
    }

    fn push_str(&mut self, text: &str) {
        let _ = std::fmt::Write::write_str(self, text);
    }

    fn push(&mut self, character: char) {
        let _ = std::fmt::Write::write_char(self, character);
    }

    fn finish(self) -> TouchstoneResult<String> {
        if self.exhausted {
            Err(error(
                "output",
                0,
                "encoded Touchstone text exceeds source byte cap",
            ))
        } else {
            Ok(self.bytes)
        }
    }
}

impl std::fmt::Write for BoundedText {
    fn write_str(&mut self, text: &str) -> std::fmt::Result {
        let remaining = self.limit.saturating_sub(self.bytes.len());
        if self.exhausted || text.len() > remaining {
            self.exhausted = true;
            return Err(std::fmt::Error);
        }
        self.bytes.push_str(text);
        Ok(())
    }
}

mod parse;

impl Touchstone {
    /// Validate an owned network before export or physical simulation.
    /// # Errors
    /// Invalid data, incompatible dimensions/metadata or excess resources.
    pub fn validate(&self, limits: TouchstoneLimits) -> TouchstoneResult<()> {
        let n = self.references.len();
        if n == 0
            || n > limits.ports
            || self.points.is_empty()
            || self.points.len() > limits.frequencies
            || self.noise.len() > limits.frequencies
        {
            return Err(error("model", 0, "invalid port/point limits"));
        }
        let cells = n
            .checked_mul(n)
            .and_then(|v| v.checked_mul(self.points.len()))
            .and_then(|v| v.checked_mul(std::mem::size_of::<Complex>()))
            .and_then(|v| {
                self.noise
                    .len()
                    .checked_mul(std::mem::size_of::<NoisePoint>())
                    .and_then(|noise| v.checked_add(noise))
            });
        if cells.is_none_or(|v| v > limits.numeric_bytes) {
            return Err(error("model", 0, "numeric storage limit exceeded"));
        }
        if self.references.iter().any(|&r| !r.is_finite() || r <= 0.)
            || self.points.iter().any(|p| {
                p.matrix.len() != n * n
                    || !p.hz.is_finite()
                    || p.hz < 0.
                    || p.matrix.iter().any(|value| !value.is_finite())
            })
            || self.points.windows(2).any(|w| w[0].hz >= w[1].hz)
        {
            return Err(error(
                "model",
                0,
                "invalid frequencies, matrix shape or references",
            ));
        }
        if self.noise.iter().any(|v| {
            !v.hz.is_finite()
                || v.hz < 0.
                || !v.min_figure_db.is_finite()
                || !v.optimum_reflection.is_finite()
                || v.optimum_reflection.magnitude() > 4.0_f64.mul_add(f64::EPSILON, 1.)
                || !v.resistance_ohms.is_finite()
                || v.resistance_ohms < 0.
        }) || self.noise.windows(2).any(|w| w[0].hz >= w[1].hz)
            || self
                .noise
                .first()
                .is_some_and(|p| n != 2 || p.hz > self.points.last().map_or(0., |last| last.hz))
        {
            return Err(error("model", 0, "invalid noise entries"));
        }
        if let Some(mixed) = &self.mixed_mode {
            if matches!(self.parameter, Parameter::H | Parameter::G)
                || mixed.iter().any(|axis| match *axis {
                    MixedPort::Single(a) => a >= n,
                    MixedPort::Differential(a, b) | MixedPort::Common(a, b) => a >= n || b >= n,
                })
            {
                return Err(error("model", 0, "invalid mixed-mode axes"));
            }
            let words = mixed.iter().map(|x| x.label()).collect::<Vec<_>>();
            mixed_axes("model", 0, &words, &self.references)?;
        }
        if matches!(self.parameter, Parameter::G | Parameter::H) && n != 2 {
            return Err(error(
                "model",
                0,
                "hybrid parameter is only defined for two ports",
            ));
        }
        if self.matrix_format != MatrixFormat::Full
            && self
                .points
                .iter()
                .any(|p| (0..n).any(|r| (0..n).any(|c| p.matrix[r * n + c] != p.matrix[c * n + r])))
        {
            return Err(error(
                "model",
                0,
                "triangular format requires symmetric matrices",
            ));
        }
        Ok(())
    }

    fn write_v2_header(&self, output: &mut BoundedText) -> TouchstoneResult<()> {
        let n = self.references.len();
        writeln!(output, "[Number of Ports] {n}")
            .map_err(|_| error("output", 0, "format failure"))?;
        if n == 2 {
            let label = match self.two_port_order {
                TwoPortOrder::N21BeforeN12 => "21_12",
                TwoPortOrder::N12BeforeN21 => "12_21",
            };
            writeln!(output, "[Two-Port Data Order] {label}")
                .map_err(|_| error("output", 0, "format failure"))?;
        }
        writeln!(output, "[Number of Frequencies] {}", self.points.len())
            .map_err(|_| error("output", 0, "format failure"))?;
        if !self.noise.is_empty() {
            writeln!(output, "[Number of Noise Frequencies] {}", self.noise.len())
                .map_err(|_| error("output", 0, "format failure"))?;
        }
        output.push_str("[Reference]");
        for &r in &self.references {
            write!(output, " {r:.17e}").map_err(|_| error("output", 0, "format failure"))?;
        }
        output.push('\n');
        if self.matrix_format != MatrixFormat::Full {
            let label = if self.matrix_format == MatrixFormat::Lower {
                "Lower"
            } else {
                "Upper"
            };
            writeln!(output, "[Matrix Format] {label}")
                .map_err(|_| error("output", 0, "format failure"))?;
        }
        if let Some(axes) = &self.mixed_mode {
            output.push_str("[Mixed-Mode Order]");
            for &axis in axes {
                write!(output, " {}", axis.label())
                    .map_err(|_| error("output", 0, "format failure"))?;
            }
            output.push('\n');
        }
        if !self.information.is_empty() {
            output.push_str("[Begin Information]\n");
            for line in &self.information {
                if !line.is_ascii()
                    || !line.bytes().all(|b| b == b'\t' || (32..127).contains(&b))
                    || line
                        .split_once('!')
                        .map_or(line.as_str(), |(part, _)| part)
                        .trim()
                        .eq_ignore_ascii_case("[End Information]")
                {
                    return Err(error("output", 0, "invalid information text"));
                }
                output.push_str(line);
                output.push('\n');
            }
            output.push_str("[End Information]\n");
        }
        output.push_str("[Network Data]\n");
        Ok(())
    }

    fn write_network_data(
        &self,
        output: &mut BoundedText,
        version: Version,
        encoding: Encoding,
    ) -> TouchstoneResult<()> {
        let n = self.references.len();
        let order = coordinates(
            n,
            self.matrix_format,
            if version.modern() {
                self.two_port_order
            } else {
                TwoPortOrder::N21BeforeN12
            },
        );
        let mut previous = None;
        for point in &self.points {
            let frequency = encoded_frequency(point.hz, self.unit, &mut previous)?;
            write!(output, "{frequency:.17e}").map_err(|_| error("output", 0, "format failure"))?;
            for (index, (r, c)) in order.iter().copied().enumerate() {
                let mut value = point.matrix[r * n + c];
                if !version.modern() {
                    let scale = legacy_factor(self.parameter, &self.references, r, c);
                    if !scale.is_finite() || scale <= 0. {
                        return Err(error(
                            "output",
                            0,
                            "unrepresentable reference normalization",
                        ));
                    }
                    value = Complex::new(value.re / scale, value.im / scale);
                }
                let (a, b) = match encoding {
                    Encoding::Ri => (value.re, value.im),
                    Encoding::Ma => (value.magnitude(), value.phase().to_degrees()),
                    Encoding::Db => {
                        let magnitude = value.magnitude();
                        if magnitude == 0. {
                            return Err(error(
                                "output",
                                0,
                                "exact zero cannot be written as finite dB",
                            ));
                        }
                        (20. * magnitude.log10(), value.phase().to_degrees())
                    }
                };
                if !a.is_finite() || !b.is_finite() {
                    return Err(error("output", 0, "unrepresentable complex encoding"));
                }
                write!(output, " {a:.17e} {b:.17e}")
                    .map_err(|_| error("output", 0, "format failure"))?;
                if !version.modern()
                    && n > 2
                    && ((c + 1) % 4 == 0 || c + 1 == n)
                    && index + 1 < order.len()
                {
                    output.push('\n');
                }
            }
            output.push('\n');
        }
        Ok(())
    }

    /// Export a verified network in the requested official Touchstone version.
    /// # Errors
    /// Unsupported format/version combinations or unrepresentable coefficients.
    pub fn write(&self, version: Version, encoding: Encoding) -> TouchstoneResult<String> {
        self.write_with_limits(version, encoding, TouchstoneLimits::default())
    }

    /// Write to an owned bounded ASCII string; the encoded byte limit is
    /// enforced *during* every append, not after allocation has grown.
    /// # Errors
    /// Invalid data, unsupported versions, or exceeded output byte/point caps.
    pub fn write_with_limits(
        &self,
        version: Version,
        encoding: Encoding,
        limits: TouchstoneLimits,
    ) -> TouchstoneResult<String> {
        self.validate(limits)?;
        if !version.modern()
            && (self.mixed_mode.is_some()
                || self.matrix_format != MatrixFormat::Full
                || !self.information.is_empty())
        {
            return Err(error(
                "output",
                0,
                "v1 cannot encode mixed-mode, triangular matrices or information sections",
            ));
        }
        if version == Version::V1_0
            && self
                .references
                .iter()
                .any(|&r| r.to_bits() != self.references[0].to_bits())
        {
            return Err(error("output", 0, "v1.0 requires equal references"));
        }
        let name = match self.parameter {
            Parameter::S => "S",
            Parameter::Y => "Y",
            Parameter::Z => "Z",
            Parameter::G => "G",
            Parameter::H => "H",
        };
        let pair = match encoding {
            Encoding::Ri => "RI",
            Encoding::Ma => "MA",
            Encoding::Db => "DB",
        };
        let mut output = BoundedText::new(limits.source_bytes);
        if version.modern() {
            writeln!(output, "[Version] {}", version.label())
                .map_err(|_| error("output", 0, "format failure"))?;
        }
        write!(output, "# {} {name} {pair} R", self.unit.label())
            .map_err(|_| error("output", 0, "format failure"))?;
        if version == Version::V1_1 {
            for &r in &self.references {
                write!(output, " {r:.17e}").map_err(|_| error("output", 0, "format failure"))?;
            }
        } else {
            write!(output, " {:.17e}", self.references[0])
                .map_err(|_| error("output", 0, "format failure"))?;
        }
        output.push('\n');
        if version.modern() {
            self.write_v2_header(&mut output)?;
        }
        self.write_network_data(&mut output, version, encoding)?;
        if !self.noise.is_empty() {
            if version.modern() {
                output.push_str("[Noise Data]\n");
            }
            let mut previous = None;
            for point in &self.noise {
                let frequency = encoded_frequency(point.hz, self.unit, &mut previous)?;
                let resistance = if version.modern() {
                    point.resistance_ohms
                } else {
                    point.resistance_ohms / self.references[0]
                };
                if !resistance.is_finite() {
                    return Err(error("output", 0, "unrepresentable noise resistance"));
                }
                writeln!(
                    output,
                    "{frequency:.17e} {:.17e} {:.17e} {:.17e} {resistance:.17e}",
                    point.min_figure_db,
                    point.optimum_reflection.magnitude().min(1.),
                    point.optimum_reflection.phase().to_degrees(),
                )
                .map_err(|_| error("output", 0, "format failure"))?;
            }
        }
        if version.modern() {
            output.push_str("[End]\n");
        }
        output.finish()
    }
}
