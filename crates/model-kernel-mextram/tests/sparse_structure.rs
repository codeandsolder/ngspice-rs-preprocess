use model_kernel_api::{PointBuffer, Result, TemperatureContext};
use model_kernel_mextram::{
    Avalanche, Layout, Model, Node, Occurrence, Polarity, ReverseGain, ThermalMode, artifact,
};

fn qualify(model: &Model, occurrence: Occurrence) -> Result<()> {
    let layout = Layout::new(model, occurrence.substrate, occurrence.thermal)?;
    let artifact = artifact(model, occurrence, [17; 16])?;
    let descriptor = artifact.descriptor();
    let g = descriptor.residual.conductance();
    let c = descriptor.residual.capacitance();
    let width = layout.count();
    assert!(g.slots() + c.slots() < 2 * width * width);
    if let Some(row) = layout.node(Node::Thermal) {
        assert_eq!(
            c.coordinates()
                .filter(|&(r, _)| r == row)
                .collect::<Vec<_>>(),
            [(row, row)]
        );
    }
    for outer in [Node::C, Node::E] {
        if let Some(row) = layout.node(outer) {
            assert!(c.coordinates().filter(|&(r, _)| r == row).count() <= 2);
        }
    }
    let prepared = artifact.prepare(
        &[occurrence.multiplicity, occurrence.gmin],
        TemperatureContext::uniform(330.15),
    )?;
    let mut buffer = PointBuffer::new(descriptor)?;
    let sign = if model.polarity == Polarity::Npn {
        1.
    } else {
        -1.
    };
    for collector in [1.2, 0.1] {
        let coordinates = (0..width)
            .map(|row| match layout.row(row) {
                Some(Node::C) => sign * (collector + 0.02),
                Some(Node::C3) => sign * (collector + 0.01),
                Some(Node::C4 | Node::C1) => sign * collector,
                Some(Node::C2) => sign * (collector - 0.01),
                Some(Node::B) => sign * 0.72,
                Some(Node::B1) => sign * 0.71,
                Some(Node::B2) => sign * 0.70,
                Some(Node::E1) => sign * 0.01,
                Some(Node::S) => sign * (-0.1),
                Some(Node::Thermal) => 15.,
                _ => 0.,
            })
            .collect::<Vec<_>>();
        artifact.evaluate(&prepared, &coordinates, &mut buffer.point())?;
    }
    Ok(())
}

#[test]
fn every_topology_and_physical_selector_has_complete_support() -> Result<()> {
    for substrate in [false, true] {
        for thermal in [
            ThermalMode::Isothermal,
            ThermalMode::Internal,
            ThermalMode::External,
        ] {
            for outer in [0., 2.] {
                for inner in [0., 3.] {
                    for polarity in [Polarity::Npn, Polarity::Pnp] {
                        for reverse_gain in [
                            ReverseGain::Basic,
                            ReverseGain::OhmicAsymptote,
                            ReverseGain::NoOhmicAsymptote,
                        ] {
                            for (distributed_base, reverse_substrate, avalanche) in [
                                (false, false, Avalanche::Basic),
                                (false, true, Avalanche::Distributed),
                                (true, false, Avalanche::Distributed),
                                (true, true, Avalanche::Basic),
                            ] {
                                let mut model = Model {
                                    polarity,
                                    reverse_gain,
                                    distributed_base,
                                    reverse_substrate,
                                    avalanche,
                                    ..Model::default()
                                };
                                model.resistances.rcblx = outer;
                                model.resistances.rcbli = inner;
                                model.junctions.cbeo = 25e-15;
                                model.junctions.cbco = 31e-15;
                                qualify(
                                    &model,
                                    Occurrence {
                                        substrate,
                                        thermal,
                                        multiplicity: 2.,
                                        ..Occurrence::default()
                                    },
                                )?;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}
