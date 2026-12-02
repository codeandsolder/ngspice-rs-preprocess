//! Single-pass grammar state, record assembly and final normalization.

use super::{
    Complex, Encoding, MatrixFormat, NetworkPoint, NoisePoint, Parameter, Touchstone,
    TouchstoneLimits, TouchstoneResult, TwoPortOrder, Unit, Version, complex_pair, coordinates,
    count, error, legacy_factor, mixed_axes, numeric, positive,
};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    Header,
    Network,
    Noise,
    Information,
    End,
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum Continuation {
    References,
    Mixed,
}

struct Parser<'a> {
    path: &'a str,
    limits: TouchstoneLimits,
    file_ports: Option<usize>,
    result: Touchstone,
    ports: Option<usize>,
    section: Section,
    continuation: Option<Continuation>,
    option_seen: bool,
    version_seen: bool,
    keywords: std::collections::BTreeSet<String>,
    ref_args: Vec<String>,
    option_refs: Vec<String>,
    mixed_args: Vec<String>,
    expected_points: Option<usize>,
    expected_noise: Option<usize>,
    pending: Vec<f64>,
    width: Option<(usize, usize)>,
    ordering: Vec<(usize, usize)>,
}

impl<'a> Parser<'a> {
    fn new(path: &'a str, limits: TouchstoneLimits) -> Self {
        let file_ports = std::path::Path::new(path)
            .extension()
            .and_then(|v| v.to_str())
            .and_then(|v| {
                let lower = v.to_ascii_lowercase();
                lower
                    .strip_prefix('s')
                    .and_then(|x| x.strip_suffix('p'))
                    .and_then(|x| x.parse::<usize>().ok())
            });
        let result = Touchstone {
            version: Version::V1_0,
            parameter: Parameter::S,
            encoding: Encoding::Ma,
            unit: Unit::GHz,
            references: Vec::new(),
            matrix_format: MatrixFormat::Full,
            two_port_order: TwoPortOrder::N21BeforeN12,
            mixed_mode: None,
            points: Vec::new(),
            noise: Vec::new(),
            information: Vec::new(),
        };
        Self {
            path,
            limits,
            file_ports,
            result,
            ports: None,
            section: Section::Header,
            continuation: None,
            option_seen: false,
            version_seen: false,
            keywords: std::collections::BTreeSet::new(),
            ref_args: Vec::new(),
            option_refs: Vec::new(),
            mixed_args: Vec::new(),
            expected_points: None,
            expected_noise: None,
            pending: Vec::new(),
            width: None,
            ordering: Vec::new(),
        }
    }

    fn line(&mut self, line: usize, physical: &str) -> TouchstoneResult<()> {
        let without_comment = physical
            .split_once('!')
            .map_or(physical, |(part, _)| part)
            .trim();
        if self.section == Section::Information {
            if without_comment.eq_ignore_ascii_case("[End Information]") {
                self.section = Section::Header;
            } else {
                self.result.information.push(physical.to_owned());
            }
            return Ok(());
        }
        if without_comment.is_empty() {
            return Ok(());
        }
        if self.section == Section::End {
            return Err(error(self.path, line, "data appears after [End]"));
        }
        if without_comment.starts_with('[') {
            self.keyword(line, without_comment)
        } else if let Some(field) = self.continuation {
            self.continued_header(line, without_comment, field)
        } else if let Some(stripped) = without_comment.strip_prefix('#') {
            self.options(line, stripped)
        } else {
            self.data(line, without_comment)
        }
    }

    fn keyword(&mut self, line: usize, without_comment: &str) -> TouchstoneResult<()> {
        if self.continuation.is_some() {
            return Err(error(
                self.path,
                line,
                "incomplete reference or mixed-mode list",
            ));
        }
        let close = without_comment
            .find(']')
            .ok_or_else(|| error(self.path, line, "unclosed keyword"))?;
        let keyword = without_comment[1..close].to_ascii_lowercase();
        let argument = without_comment[close + 1..].trim();
        if !self.keywords.insert(keyword.clone()) {
            return Err(error(self.path, line, format!("duplicate [{keyword}]")));
        }
        match keyword.as_str() {
            "begin information" | "network data" | "noise data" | "end" => {
                self.section_keyword(line, &keyword, argument)?;
            }
            _ => self.header_keyword(line, &keyword, argument)?,
        }
        if let Some(field) = self.continuation {
            let len = if field == Continuation::References {
                self.ref_args.len()
            } else {
                self.mixed_args.len()
            };
            if len > self.ports.unwrap_or_default() {
                return Err(error(self.path, line, "too many header arguments"));
            }
            if len == self.ports.unwrap_or_default() {
                self.continuation = None;
            }
        }
        Ok(())
    }

    fn header_keyword(
        &mut self,
        line: usize,
        keyword: &str,
        argument: &str,
    ) -> TouchstoneResult<()> {
        let modern_header = self.result.version.modern() && self.section == Section::Header;
        let declared_ports = modern_header && self.ports.is_some();
        let two_port_header = modern_header && self.ports == Some(2);
        match keyword {
            "version"
                if !self.option_seen && !self.version_seen && self.section == Section::Header =>
            {
                self.result.version = match argument {
                    "2.0" => Version::V2_0,
                    "2.1" => Version::V2_1,
                    _ => return Err(error(self.path, line, "unsupported version")),
                };
                self.version_seen = true;
            }
            "number of ports"
                if self.result.version.modern() && self.option_seen && self.ports.is_none() =>
            {
                self.ports = Some(count(self.path, line, argument, self.limits.ports)?);
            }
            "number of frequencies" if declared_ports => {
                self.expected_points =
                    Some(count(self.path, line, argument, self.limits.frequencies)?);
            }
            "number of noise frequencies" if two_port_header => {
                self.expected_noise =
                    Some(count(self.path, line, argument, self.limits.frequencies)?);
            }
            "reference" if declared_ports => {
                self.ref_args.extend(
                    argument
                        .split_ascii_whitespace()
                        .take(self.ports.unwrap_or_default().saturating_add(1))
                        .map(str::to_owned),
                );
                self.continuation = Some(Continuation::References);
            }
            "mixed-mode order" if declared_ports => {
                self.mixed_args.extend(
                    argument
                        .split_ascii_whitespace()
                        .take(self.ports.unwrap_or_default().saturating_add(1))
                        .map(str::to_owned),
                );
                self.continuation = Some(Continuation::Mixed);
            }
            "matrix format" if declared_ports => {
                self.result.matrix_format = match argument.to_ascii_lowercase().as_str() {
                    "full" => MatrixFormat::Full,
                    "lower" => MatrixFormat::Lower,
                    "upper" => MatrixFormat::Upper,
                    _ => return Err(error(self.path, line, "invalid matrix format")),
                };
            }
            "two-port data order" if two_port_header => {
                self.result.two_port_order = match argument {
                    "21_12" => TwoPortOrder::N21BeforeN12,
                    "12_21" => TwoPortOrder::N12BeforeN21,
                    _ => return Err(error(self.path, line, "invalid two-port data order")),
                };
            }
            _ => {
                return Err(self.misplaced_keyword(line, keyword));
            }
        }
        Ok(())
    }

    fn section_keyword(
        &mut self,
        line: usize,
        keyword: &str,
        argument: &str,
    ) -> TouchstoneResult<()> {
        match keyword {
            "begin information"
                if self.result.version.modern()
                    && self.ports.is_some()
                    && self.section == Section::Header
                    && argument.is_empty() =>
            {
                self.section = Section::Information;
            }
            "network data"
                if declared_ports && self.expected_points.is_some() && argument.is_empty() =>
            {
                self.section = Section::Network;
            }
            "noise data"
                if self.result.version.modern()
                    && self.section == Section::Network
                    && self.pending.is_empty()
                    && self.expected_noise.is_some()
                    && argument.is_empty() =>
            {
                if self.result.points.len() != self.expected_points.unwrap_or_default() {
                    return Err(error(self.path, line, "incomplete network block"));
                }
                self.section = Section::Noise;
            }
            "end"
                if self.result.version.modern()
                    && matches!(self.section, Section::Network | Section::Noise)
                    && self.pending.is_empty()
                    && argument.is_empty() =>
            {
                self.section = Section::End;
            }
            _ => {
                return Err(self.misplaced_keyword(line, keyword));
            }
        }
        Ok(())
    }

    fn misplaced_keyword(&self, line: usize, keyword: &str) -> super::TouchstoneError {
        error(
            self.path,
            line,
            format!("misplaced or unsupported [{keyword}]"),
        )
    }

    fn continued_header(
        &mut self,
        line: usize,
        without_comment: &str,
        field: Continuation,
    ) -> TouchstoneResult<()> {
        let target = if field == Continuation::References {
            &mut self.ref_args
        } else {
            &mut self.mixed_args
        };
        let n = self.ports.unwrap_or_default();
        target.extend(
            without_comment
                .split_ascii_whitespace()
                .take(n.saturating_sub(target.len()).saturating_add(1))
                .map(str::to_owned),
        );
        if target.len() > n {
            return Err(error(
                self.path,
                line,
                "too many reference/mixed-mode arguments",
            ));
        }
        if target.len() == n {
            self.continuation = None;
        }
        Ok(())
    }

    fn options(&mut self, line: usize, stripped: &str) -> TouchstoneResult<()> {
        if self.option_seen {
            return Ok(());
        } // Subsequent option lines are ignored by IBIS.
        if self.section != Section::Header {
            return Err(error(self.path, line, "option line after network data"));
        }
        self.option_seen = true;
        let mut args = stripped.split_ascii_whitespace().peekable();
        while let Some(word) = args.next() {
            match word.to_ascii_uppercase().as_str() {
                "HZ" => self.result.unit = Unit::Hz,
                "KHZ" => self.result.unit = Unit::KHz,
                "MHZ" => self.result.unit = Unit::MHz,
                "GHZ" => self.result.unit = Unit::GHz,
                "S" => self.result.parameter = Parameter::S,
                "Y" => self.result.parameter = Parameter::Y,
                "Z" => self.result.parameter = Parameter::Z,
                "G" => self.result.parameter = Parameter::G,
                "H" => self.result.parameter = Parameter::H,
                "RI" => self.result.encoding = Encoding::Ri,
                "MA" => self.result.encoding = Encoding::Ma,
                "DB" => self.result.encoding = Encoding::Db,
                "R" => {
                    if !self.option_refs.is_empty() {
                        return Err(error(self.path, line, "duplicate reference option"));
                    }
                    // v1.0 permits option tokens in arbitrary order:
                    // `# S R 100 GHz RI` is legal. Collect only numeric
                    // reference fields, then resume parsing options.
                    while args.peek().is_some_and(|word| word.parse::<f64>().is_ok()) {
                        if let Some(value) = args.next() {
                            if self.option_refs.len() >= self.limits.ports {
                                return Err(error(self.path, line, "too many option references"));
                            }
                            self.option_refs.push(value.to_owned());
                        }
                    }
                    if self.option_refs.len() > 1 && args.peek().is_some() {
                        return Err(error(
                            self.path,
                            line,
                            "per-port references must end the option line",
                        ));
                    }
                    if self.option_refs.is_empty() {
                        return Err(error(self.path, line, "R requires a reference impedance"));
                    }
                }
                _ => return Err(error(self.path, line, format!("bad option token {word}"))),
            }
        }
        if !self.result.version.modern() {
            self.ports = self.file_ports;
        }
        Ok(())
    }

    fn data(&mut self, line: usize, without_comment: &str) -> TouchstoneResult<()> {
        if !self.option_seen {
            return Err(error(self.path, line, "missing option line"));
        }
        if self.section == Section::Header {
            if self.result.version.modern() {
                return Err(error(self.path, line, "missing [Network Data]"));
            }
            self.section = Section::Network;
        }
        let n = self
            .ports
            .ok_or_else(|| error(self.path, line, "cannot infer port count from filename"))?;
        if n == 0 || n > self.limits.ports {
            return Err(error(self.path, line, "port cap exceeded"));
        }
        if matches!(self.result.parameter, Parameter::H | Parameter::G) && n != 2 {
            return Err(error(
                self.path,
                line,
                "hybrid H/G parameters require two ports",
            ));
        }
        if self.width.is_none() {
            self.prepare_width(line, n)?;
        }
        if self.section == Section::Network {
            // Legacy noise starts at a lower frequency than the preceding
            // network records, and its five fields occupy one physical line.
            let words = without_comment.split_ascii_whitespace();
            if !self.result.version.modern()
                && n == 2
                && self.pending.is_empty()
                && words.clone().take(6).count() == 5
                && self.result.points.last().is_some_and(|p| {
                    words
                        .clone()
                        .next()
                        .unwrap_or_default()
                        .parse::<f64>()
                        .is_ok_and(|f| f * self.result.unit.scale() <= p.hz)
                })
            {
                self.section = Section::Noise;
            }
        }
        match self.section {
            Section::Network => self.network_line(line, n, without_comment),
            Section::Noise => self.noise_line(line, n, without_comment),
            _ => Err(error(self.path, line, "numeric data in unexpected section")),
        }
    }

    fn prepare_width(&mut self, line: usize, n: usize) -> TouchstoneResult<()> {
        let entries = n
            .checked_mul(n)
            .and_then(|square| match self.result.matrix_format {
                MatrixFormat::Full => Some(square),
                _ => n
                    .checked_add(1)
                    .and_then(|k| n.checked_mul(k))
                    .map(|v| v / 2),
            })
            .ok_or_else(|| error(self.path, line, "matrix dimensions overflow"))?;
        let record = entries
            .checked_mul(2)
            .and_then(|v| v.checked_add(1))
            .ok_or_else(|| error(self.path, line, "row dimensions overflow"))?;
        let matrix_bytes = n
            .checked_mul(n)
            .and_then(|v| v.checked_mul(std::mem::size_of::<Complex>()))
            .ok_or_else(|| error(self.path, line, "network storage overflow"))?;
        if matrix_bytes > self.limits.numeric_bytes
            || record
                .checked_mul(std::mem::size_of::<f64>())
                .is_none_or(|v| v > self.limits.numeric_bytes)
        {
            return Err(error(
                self.path,
                line,
                "one network record exceeds the numeric budget",
            ));
        }
        self.pending
            .try_reserve(record)
            .map_err(|_| error(self.path, line, "cannot reserve numeric row"))?;
        self.ordering = coordinates(n, self.result.matrix_format, self.result.two_port_order);
        self.width = Some((record, matrix_bytes));
        Ok(())
    }

    fn network_line(
        &mut self,
        line: usize,
        n: usize,
        without_comment: &str,
    ) -> TouchstoneResult<()> {
        let (record, matrix_bytes) = self.width.unwrap_or_default();
        let words = without_comment.split_ascii_whitespace();
        if !self.result.version.modern() {
            let fields = words.clone().take(10).count();
            let frequency = usize::from(self.pending.is_empty());
            let col = (self.pending.len().saturating_sub(1) / 2) % n;
            let max_pairs = if n <= 2 {
                (record - self.pending.len() - frequency) / 2
            } else {
                (n - col).min(4)
            };
            let data_fields = fields.saturating_sub(frequency);
            let pairs = data_fields / 2;
            if fields <= frequency
                || data_fields % 2 != 0
                || pairs > max_pairs
                || ((3..=4).contains(&n) && pairs != max_pairs)
            {
                return Err(error(self.path, line, "invalid legacy network row width"));
            }
        }
        let mut complete = false;
        for word in words {
            if complete {
                return Err(error(self.path, line, "frequency must start on a new line"));
            }
            self.pending.push(numeric(self.path, line, word)?);
            if self.pending.len() == record {
                self.complete_network_point(line, n, matrix_bytes)?;
                complete = true;
            }
        }
        Ok(())
    }

    fn complete_network_point(
        &mut self,
        line: usize,
        n: usize,
        matrix_bytes: usize,
    ) -> TouchstoneResult<()> {
        if self.result.points.len() >= self.limits.frequencies
            || self
                .result
                .points
                .len()
                .checked_add(1)
                .and_then(|count| count.checked_mul(matrix_bytes))
                .is_none_or(|bytes| bytes > self.limits.numeric_bytes)
        {
            return Err(error(
                self.path,
                line,
                "network point or retained memory limit exceeded",
            ));
        }
        let hz = self.pending[0] * self.result.unit.scale();
        if !hz.is_finite() || hz < 0. || self.result.points.last().is_some_and(|p| hz <= p.hz) {
            return Err(error(
                self.path,
                line,
                "network frequencies must increase strictly",
            ));
        }
        let mut matrix = vec![Complex::ZERO; n * n];
        for (pair, (r, c)) in self.ordering.iter().copied().enumerate() {
            let value = complex_pair(
                self.path,
                line,
                self.pending[2 * pair + 1],
                self.pending[2 * pair + 2],
                self.result.encoding,
            )?;
            matrix[r * n + c] = value;
            if self.result.matrix_format != MatrixFormat::Full {
                matrix[c * n + r] = value;
            }
        }
        self.result.points.push(NetworkPoint { hz, matrix });
        self.pending.clear();
        if self
            .expected_points
            .is_some_and(|limit| self.result.points.len() > limit)
        {
            return Err(error(self.path, line, "too many network frequencies"));
        }
        Ok(())
    }

    fn noise_line(&mut self, line: usize, n: usize, without_comment: &str) -> TouchstoneResult<()> {
        let (_, matrix_bytes) = self.width.unwrap_or_default();
        let values = without_comment
            .split_ascii_whitespace()
            .take(6)
            .map(|x| numeric(self.path, line, x))
            .collect::<TouchstoneResult<Vec<_>>>()?;
        if n != 2 || values.len() != 5 || !self.pending.is_empty() {
            return Err(error(
                self.path,
                line,
                "noise section only permits five fields per two-port line",
            ));
        }
        let hz = values[0] * self.result.unit.scale();
        if !hz.is_finite() || hz < 0. || self.result.noise.last().is_some_and(|p| hz <= p.hz) {
            return Err(error(
                self.path,
                line,
                "noise frequencies must increase strictly",
            ));
        }
        if !(0. ..=1.).contains(&values[2]) || values[4] < 0. {
            return Err(error(
                self.path,
                line,
                "invalid optimum noise reflection or resistance",
            ));
        }
        let rad = values[3].to_radians();
        self.result.noise.push(NoisePoint {
            hz,
            min_figure_db: values[1],
            optimum_reflection: Complex::new(values[2] * rad.cos(), values[2] * rad.sin()),
            resistance_ohms: values[4],
        });
        if self
            .result
            .points
            .len()
            .checked_mul(matrix_bytes)
            .and_then(|bytes| {
                self.result
                    .noise
                    .len()
                    .checked_mul(std::mem::size_of::<NoisePoint>())
                    .and_then(|noise| bytes.checked_add(noise))
            })
            .is_none_or(|bytes| bytes > self.limits.numeric_bytes)
            || self.result.noise.len() > self.limits.frequencies
            || self
                .expected_noise
                .is_some_and(|limit| self.result.noise.len() > limit)
        {
            return Err(error(self.path, line, "noise count budget exceeded"));
        }
        Ok(())
    }

    fn finish(mut self) -> TouchstoneResult<Touchstone> {
        if !self.option_seen || self.ports.is_none() {
            return Err(error(self.path, 0, "missing options or port count"));
        }
        if self.continuation.is_some() || self.section == Section::Information {
            return Err(error(self.path, 0, "unfinished section or header list"));
        }
        let n = self.ports.unwrap_or_default();
        if n == 0 || n > self.limits.ports {
            return Err(error(self.path, 0, "port count exceeds budget"));
        }
        if self.result.version.modern()
            && (!self.version_seen
                || self.section != Section::End
                || !self.keywords.contains("network data")
                || self.expected_points.is_none())
        {
            return Err(error(
                self.path,
                0,
                "v2 requires [Version], [Number of Frequencies], [Network Data] and [End]",
            ));
        }
        if self.result.version.modern() && n == 2 && !self.keywords.contains("two-port data order")
        {
            return Err(error(
                self.path,
                0,
                "two-port v2 requires [Two-Port Data Order]",
            ));
        }
        if !self.pending.is_empty()
            || self.result.points.is_empty()
            || self
                .expected_points
                .is_some_and(|want| want != self.result.points.len())
        {
            return Err(error(
                self.path,
                0,
                "network frequency record count mismatch",
            ));
        }
        if self
            .expected_noise
            .is_some_and(|want| want != self.result.noise.len())
        {
            return Err(error(self.path, 0, "noise frequency record count mismatch"));
        }
        let default_reference = self.references(n)?;
        self.normalize_legacy(n, default_reference)?;
        if self
            .result
            .points
            .iter()
            .flat_map(|point| &point.matrix)
            .any(|v| !v.is_finite())
            || self
                .result
                .noise
                .iter()
                .any(|p| !p.resistance_ohms.is_finite())
        {
            return Err(error(
                self.path,
                0,
                "normalization produced non-finite coefficients",
            ));
        }
        if !self.result.noise.is_empty()
            && (n != 2 || self.result.noise[0].hz > self.result.points.last().map_or(0., |p| p.hz))
        {
            return Err(error(
                self.path,
                0,
                "invalid two-port noise frequency range",
            ));
        }
        self.result.validate(self.limits)?;
        Ok(self.result)
    }

    fn references(&mut self, n: usize) -> TouchstoneResult<f64> {
        if !self.result.version.modern() && self.option_refs.len() == n && n > 1 {
            self.result.version = Version::V1_1;
        }
        if self.option_refs.len() > 1
            && (self.result.version.modern() || self.option_refs.len() != n)
        {
            return Err(error(self.path, 0, "wrong number of R reference arguments"));
        }
        let default_reference = self
            .option_refs
            .first()
            .map(|word| positive(self.path, 0, word))
            .transpose()?
            .unwrap_or(50.);
        self.result.references = if self.ref_args.is_empty() {
            if self.result.version == Version::V1_1 {
                self.option_refs
                    .iter()
                    .map(|word| positive(self.path, 0, word))
                    .collect::<TouchstoneResult<Vec<_>>>()?
            } else {
                vec![default_reference; n]
            }
        } else {
            if self.ref_args.len() != n {
                return Err(error(self.path, 0, "[Reference] requires N impedances"));
            }
            self.ref_args
                .iter()
                .map(|word| positive(self.path, 0, word))
                .collect::<TouchstoneResult<Vec<_>>>()?
        };
        if !self.mixed_args.is_empty() {
            self.result.mixed_mode = Some(mixed_axes(
                self.path,
                0,
                &self.mixed_args,
                &self.result.references,
            )?);
        }
        if self.result.mixed_mode.is_some()
            && matches!(self.result.parameter, Parameter::H | Parameter::G)
        {
            return Err(error(self.path, 0, "mixed-mode H/G matrices are invalid"));
        }
        Ok(default_reference)
    }

    fn normalize_legacy(&mut self, n: usize, default_reference: f64) -> TouchstoneResult<()> {
        if !self.result.version.modern() {
            // Touchstone 1.x normalizes Y and Z by its reference resistances.
            // Store physical siemens/ohms, independent from on-disk version.
            for point in &mut self.result.points {
                for r in 0..n {
                    for c in 0..n {
                        let factor =
                            legacy_factor(self.result.parameter, &self.result.references, r, c);
                        if !factor.is_finite() || factor <= 0. {
                            return Err(error(
                                self.path,
                                0,
                                "unrepresentable reference normalization",
                            ));
                        }
                        let value = point.matrix[r * n + c];
                        point.matrix[r * n + c] =
                            Complex::new(value.re * factor, value.im * factor);
                    }
                }
            }
            for point in &mut self.result.noise {
                point.resistance_ohms *= default_reference;
            }
        }
        Ok(())
    }
}

impl Touchstone {
    /// Parse a complete bounded Touchstone file. Version-1 files require a
    /// .sNp filename to infer port count; v2 declares it inside the file.
    /// # Errors
    /// Unsupported/invalid syntax, failed numeric conversion, violated
    /// resource caps or physically invalid reference impedances.
    pub fn parse(source: &str, path: &str, limits: TouchstoneLimits) -> TouchstoneResult<Self> {
        if source.len() > limits.source_bytes
            || !source
                .as_bytes()
                .iter()
                .all(|&b| b == b'\t' || b == b'\r' || b == b'\n' || (32..127).contains(&b))
        {
            return Err(error(
                path,
                0,
                "file is too large or contains non-ASCII bytes",
            ));
        }
        let mut parser = Parser::new(path, limits);
        for (index, physical) in source
            .split('\n')
            .flat_map(|line| line.strip_suffix('\r').unwrap_or(line).split('\r'))
            .enumerate()
        {
            parser.line(index + 1, physical)?;
        }
        parser.finish()
    }
}
