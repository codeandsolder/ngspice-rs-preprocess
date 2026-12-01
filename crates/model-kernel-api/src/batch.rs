//! Homogeneous reusable lane-major workspaces. The kernel can specialize the
//! scalar traversal with a generated or SIMD implementation.

use std::sync::Arc;

use crate::{
    Artifact, Capability, Descriptor, Error, Kernel, Point, Prepared, Result, TemperatureContext,
    allocate, allocate_tolerances, noise, residual,
};

/// Persistent contiguous output buffers for a homogeneous tile.
#[derive(Debug)]
pub struct BatchOutput {
    width: usize,
    lanes: usize,
    terms: usize,
    pub current: Vec<f64>,
    pub conductance: Vec<f64>,
    pub charge: Vec<f64>,
    pub capacitance: Vec<f64>,
    pub residual: Vec<f64>,
    pub tolerances: Vec<residual::AbsoluteTolerance>,
}

impl BatchOutput {
    /// # Errors
    /// Invalid dimensions, overflow or allocation.
    pub fn new(descriptor: &Descriptor, lanes: usize) -> Result<Self> {
        let width = descriptor.equations.len();
        let terms = descriptor.residual.terms().len();
        let contributions = terms
            .checked_mul(lanes)
            .ok_or(Error::Shape("batch contribution dimensions"))?;
        if width < 2 || lanes == 0 {
            return Err(Error::Shape("batch dimensions"));
        }
        let cells = width
            .checked_mul(lanes)
            .ok_or(Error::Shape("batch dimensions"))?;
        let entries = cells
            .checked_mul(width)
            .ok_or(Error::Shape("batch dimensions"))?;
        Ok(Self {
            width,
            lanes,
            terms,
            current: allocate(cells)?,
            conductance: allocate(entries)?,
            charge: allocate(cells)?,
            capacitance: allocate(entries)?,
            residual: allocate(contributions)?,
            tolerances: allocate_tolerances(cells)?,
        })
    }

    #[must_use = "the lane count determines the batch shape"]
    pub const fn lanes(&self) -> usize {
        self.lanes
    }

    #[must_use = "the coordinate width determines the batch shape"]
    pub const fn width(&self) -> usize {
        self.width
    }

    /// # Errors
    /// Invalid lane or mutated buffer shape.
    pub fn point(&mut self, lane: usize) -> Result<Point<'_>> {
        if lane >= self.lanes {
            return Err(Error::Shape("batch lane"));
        }
        let row = lane * self.width..(lane + 1) * self.width;
        let jac = row.start * self.width..row.end * self.width;
        let terms = lane * self.terms..(lane + 1) * self.terms;
        Ok(Point {
            current: self
                .current
                .get_mut(row.clone())
                .ok_or(Error::Shape("batch current"))?,
            charge: self
                .charge
                .get_mut(row.clone())
                .ok_or(Error::Shape("batch charge"))?,
            conductance: self
                .conductance
                .get_mut(jac.clone())
                .ok_or(Error::Shape("batch Jacobian"))?,
            capacitance: self
                .capacitance
                .get_mut(jac)
                .ok_or(Error::Shape("batch storage Jacobian"))?,
            residual: residual::Output {
                values: self
                    .residual
                    .get_mut(terms)
                    .ok_or(Error::Shape("batch physical contributions"))?,
                tolerances: self
                    .tolerances
                    .get_mut(row)
                    .ok_or(Error::Shape("batch physical tolerances"))?,
            },
        })
    }

    const fn validate_shape(&self) -> Result<()> {
        let cells = self.width * self.lanes;
        let entries = cells * self.width;
        if self.current.len() != cells
            || self.charge.len() != cells
            || self.conductance.len() != entries
            || self.capacitance.len() != entries
            || self.residual.len() != self.lanes * self.terms
            || self.tolerances.len() != cells
        {
            return Err(Error::Shape("batch buffer dimensions"));
        }
        Ok(())
    }

    fn reset(&mut self, capability: Capability) -> Result<()> {
        self.validate_shape()?;
        for lane in 0..self.lanes {
            self.point(lane)?.reset(capability);
        }
        Ok(())
    }

    fn validate(&mut self, descriptor: &Descriptor) -> Result<()> {
        self.validate_shape()?;
        for lane in 0..self.lanes {
            self.point(lane)?.validate(descriptor)?;
        }
        Ok(())
    }
}

/// Prepared data for homogeneous lanes stored contiguously, tied to one
/// immutable artifact. Create or replace tiles outside the numerical loop.
#[derive(Debug)]
pub struct PreparedTile<K: Kernel> {
    artifact: Arc<Artifact<K>>,
    data: Vec<K::Prepared>,
    references: Vec<f64>,
}

/// Recipe for one changed lane. Parameter order and ambient units are
/// identical to standalone preparation.
#[derive(Clone, Copy, Debug)]
pub struct LaneUpdate<'a> {
    pub lane: usize,
    pub values: &'a [f64],
    pub temperature: TemperatureContext,
}

/// Validated replacements holding exclusive access to the target tile.
///
/// Dropping this transaction leaves every original lane unchanged.
/// Multiple disjoint tiles may be staged before any of them is committed.
#[must_use = "commit the validated replacements or explicitly discard them"]
pub struct LaneTransaction<'a, K: Kernel> {
    tile: &'a mut PreparedTile<K>,
    prepared: Vec<(usize, K::Prepared, f64)>,
}

impl<K: Kernel> LaneTransaction<'_, K> {
    /// Install the already prepared lanes. Cannot fail a domain or shape
    /// check: all checks and allocation completed during staging.
    pub fn commit(self) {
        for (lane, data, reference) in self.prepared {
            self.tile.data[lane] = data;
            self.tile.references[lane] = reference;
        }
    }
}

impl<K: Kernel> PreparedTile<K> {
    /// Prepare an independent candidate in every lane, preserving order.
    ///
    /// # Errors
    /// Invalid model inputs or allocation.
    pub fn new(
        artifact: &Arc<Artifact<K>>,
        candidates: &[(&[f64], TemperatureContext)],
    ) -> Result<Self> {
        if candidates.is_empty() {
            return Err(Error::Shape("empty prepared tile"));
        }
        let mut data = Vec::new();
        data.try_reserve_exact(candidates.len())
            .map_err(|_| Error::Allocation)?;
        let mut references = Vec::new();
        references
            .try_reserve_exact(candidates.len())
            .map_err(|_| Error::Allocation)?;
        for &(values, temperature) in candidates {
            data.push(artifact.prepare_data(values, temperature)?);
            references.push(temperature.reference_kelvin);
        }
        Ok(Self {
            artifact: Arc::clone(artifact),
            data,
            references,
        })
    }

    /// Consume standalone prepared instances without preparing them again.
    /// The destination remains one contiguous typed array, not a collection
    /// of individually allocated or type-erased lanes.
    ///
    /// # Errors
    /// Empty input, foreign artifact (even with the same fingerprint), or
    /// allocation failure.
    pub fn from_prepared(artifact: &Arc<Artifact<K>>, instances: Vec<Prepared<K>>) -> Result<Self> {
        if instances.is_empty() {
            return Err(Error::Shape("empty prepared tile"));
        }
        for instance in &instances {
            artifact.check(instance)?;
        }
        let mut data = Vec::new();
        data.try_reserve_exact(instances.len())
            .map_err(|_| Error::Allocation)?;
        let mut references = Vec::new();
        references
            .try_reserve_exact(instances.len())
            .map_err(|_| Error::Allocation)?;
        for instance in instances {
            data.push(instance.data);
            references.push(instance.reference_kelvin);
        }
        Ok(Self {
            artifact: Arc::clone(artifact),
            data,
            references,
        })
    }

    #[must_use = "the lane count determines valid lane ordinals"]
    pub const fn lanes(&self) -> usize {
        self.data.len()
    }

    /// The immutable artifact descriptor shared by every prepared lane.
    #[must_use = "the descriptor sizes the caller-owned output workspace"]
    pub fn descriptor(&self) -> &Descriptor {
        self.artifact.descriptor()
    }

    /// Stage only changed lanes, without cloning or preparing unaffected
    /// physical data. Validation precedes every mutation; a failed stage or
    /// discarded transaction leaves this candidate intact. Exclusive access
    /// prevents stale transactions and borrowed lane evaluation during commit.
    ///
    /// # Errors
    /// Foreign artifact, duplicate or out-of-range lane, allocation, or
    /// invalid candidate inputs including structural changes.
    pub fn stage_replacements(
        &mut self,
        artifact: &Artifact<K>,
        updates: &[LaneUpdate<'_>],
    ) -> Result<LaneTransaction<'_, K>> {
        if !std::ptr::eq(artifact, self.artifact.as_ref()) {
            return Err(Error::ForeignArtifact);
        }
        let mut ordered = Vec::new();
        ordered
            .try_reserve_exact(updates.len())
            .map_err(|_| Error::Allocation)?;
        ordered.extend_from_slice(updates);
        ordered.sort_unstable_by_key(|update| update.lane);
        if ordered
            .last()
            .is_some_and(|update| update.lane >= self.data.len())
        {
            return Err(Error::Shape("replacement lane"));
        }
        if ordered.windows(2).any(|pair| pair[0].lane == pair[1].lane) {
            return Err(Error::Shape("duplicate replacement lane"));
        }
        let mut prepared = Vec::new();
        prepared
            .try_reserve_exact(ordered.len())
            .map_err(|_| Error::Allocation)?;
        for update in ordered {
            let data = self
                .artifact
                .prepare_data(update.values, update.temperature)?;
            prepared.push((update.lane, data, update.temperature.reference_kelvin));
        }
        Ok(LaneTransaction {
            tile: self,
            prepared,
        })
    }

    /// Evaluate exactly the same prepared lane used by specialized batch
    /// dispatch, without constructing an additional scalar instance.
    ///
    /// # Errors
    /// Invalid lane, input shape, domain or invalid output.
    pub fn evaluate_lane(
        &self,
        lane: usize,
        coordinates: &[f64],
        out: &mut Point<'_>,
    ) -> Result<()> {
        let data = self.data.get(lane).ok_or(Error::Shape("prepared lane"))?;
        self.artifact
            .evaluate_data(data, self.references[lane], coordinates, out)
    }

    /// Evaluate the exact physical Taylor germ from an existing prepared lane.
    ///
    /// # Errors
    /// Invalid lane, unsupported capability/order, shape or physical domain.
    pub fn evaluate_lane_taylor(
        &self,
        lane: usize,
        input: crate::taylor::TaylorInput<'_>,
        out: &mut crate::taylor::TaylorPoint<'_>,
    ) -> Result<()> {
        out.guards.reset();
        let data = self.data.get(lane).ok_or(Error::Shape("prepared lane"))?;
        self.artifact
            .evaluate_taylor_data(data, self.references[lane], input, out)
    }

    /// Evaluate source noise directly from the existing prepared lane.
    ///
    /// # Errors
    /// Invalid lane, bias/frequency or unsupported/invalid noise.
    pub fn evaluate_lane_noise(
        &self,
        lane: usize,
        coordinates: &[f64],
        frequency: f64,
        sink: &mut dyn noise::Sink,
    ) -> Result<()> {
        let data = self.data.get(lane).ok_or(Error::Shape("prepared lane"))?;
        self.artifact
            .evaluate_noise_data(data, self.references[lane], coordinates, frequency, sink)
    }

    /// Linearize one existing prepared lane without copying or repreparing it.
    ///
    /// # Errors
    /// Invalid lane, trial coordinates or unsupported declared policy.
    pub fn linearize_lane_trial(
        &self,
        lane: usize,
        input: crate::trial::TrialInput<'_>,
        coordinates: &mut [f64],
    ) -> Result<crate::trial::TrialOutcome> {
        let data = self.data.get(lane).ok_or(Error::Shape("prepared lane"))?;
        crate::trial::linearize(
            &self.artifact,
            data,
            self.references[lane],
            input,
            coordinates,
        )
    }

    /// Check the additional convergence condition for one existing lane.
    ///
    /// # Errors
    /// Invalid lane, sample, tolerance or unsupported declared policy.
    pub fn check_lane_trial_convergence(
        &self,
        lane: usize,
        input: crate::trial::ConvergenceInput<'_>,
    ) -> Result<crate::trial::Convergence> {
        let data = self.data.get(lane).ok_or(Error::Shape("prepared lane"))?;
        crate::trial::convergence(&self.artifact, data, self.references[lane], input)
    }

    /// Linearize each lane independently using exactly the scalar trial contract.
    /// Discard all output on failure; no prepared lane or history is modified.
    ///
    /// # Errors
    /// Shape, invalid trial point or an unsupported declared policy.
    pub fn linearize_trials(
        &self,
        inputs: &[crate::trial::TrialInput<'_>],
        coordinates: &mut [f64],
        outcomes: &mut [crate::trial::TrialOutcome],
    ) -> Result<()> {
        let width = self.artifact.descriptor().equations.len();
        if inputs.len() != self.data.len()
            || outcomes.len() != self.data.len()
            || self.data.len().checked_mul(width) != Some(coordinates.len())
        {
            return Err(Error::Shape("trial tile input"));
        }
        for ((((prepared, &reference), input), point), outcome) in self
            .data
            .iter()
            .zip(&self.references)
            .zip(inputs)
            .zip(coordinates.chunks_exact_mut(width))
            .zip(outcomes)
        {
            *outcome = crate::trial::linearize(&self.artifact, prepared, reference, *input, point)?;
        }
        Ok(())
    }

    /// Apply the same independent additional convergence test in every lane.
    ///
    /// # Errors
    /// Shape, invalid samples or unsupported declared policy. Discard outputs
    /// on failure, including any completed earlier lanes.
    pub fn check_trial_convergence(
        &self,
        inputs: &[crate::trial::ConvergenceInput<'_>],
        results: &mut [crate::trial::Convergence],
    ) -> Result<()> {
        if inputs.len() != self.data.len() || results.len() != self.data.len() {
            return Err(Error::Shape("convergence tile input"));
        }
        for (((prepared, &reference), input), result) in self
            .data
            .iter()
            .zip(&self.references)
            .zip(inputs)
            .zip(results)
        {
            *result = crate::trial::convergence(&self.artifact, prepared, reference, *input)?;
        }
        Ok(())
    }

    /// Evaluate contiguous lanes with no new allocation.
    ///
    /// # Errors
    /// Wrong shape, nonfinite input or invalid family output.
    pub fn evaluate(&self, coordinates: &[f64], out: &mut BatchOutput) -> Result<()> {
        let descriptor = self.artifact.descriptor();
        if self.data.len() != out.lanes
            || descriptor.equations.len() != out.width
            || descriptor.residual.terms().len() != out.terms
            || coordinates.len() != out.width * out.lanes
        {
            return Err(Error::Shape("tile input"));
        }
        for (&reference, lane) in self
            .references
            .iter()
            .zip(coordinates.chunks_exact(out.width))
        {
            self.artifact.check_coordinates(reference, lane)?;
        }
        out.reset(descriptor.charge)?;
        self.artifact
            .kernel
            .evaluate_batch(&self.data, coordinates, out)?;
        out.validate(descriptor)
    }
}

/// Default nonallocating scalar traversal for specialized family kernels.
///
/// # Errors
/// Invalid tile shape or family evaluation failure.
pub fn evaluate_scalar_tile<K: Kernel + ?Sized>(
    kernel: &K,
    prepared: &[K::Prepared],
    coordinates: &[f64],
    out: &mut BatchOutput,
) -> Result<()> {
    if prepared.len() != out.lanes || coordinates.len() != out.width * out.lanes {
        return Err(Error::Shape("scalar tile input"));
    }
    for (lane, (instance, coords)) in prepared
        .iter()
        .zip(coordinates.chunks_exact(out.width))
        .enumerate()
    {
        kernel.evaluate(instance, coords, &mut out.point(lane)?)?;
    }
    Ok(())
}

impl<K: crate::ac::AcKernel> PreparedTile<K> {
    /// Evaluate the exact frequency-domain response of an existing lane,
    /// without copying or preparing another candidate.
    /// # Errors
    /// Invalid lane, bias, frequency, capability or admittance output.
    pub fn evaluate_lane_ac(
        &self,
        lane: usize,
        coordinates: &[f64],
        omega: f64,
        out: &mut crate::ac::AcPoint<'_>,
    ) -> Result<()> {
        let data = self.data.get(lane).ok_or(Error::Shape("prepared lane"))?;
        self.artifact
            .evaluate_ac_data(data, self.references[lane], coordinates, omega, out)
    }
}
