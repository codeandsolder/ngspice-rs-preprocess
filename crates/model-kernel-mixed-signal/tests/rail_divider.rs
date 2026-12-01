//! Independent binary64-extreme witnesses for rail-divider material.
use model_kernel_api::Result;
use model_kernel_mixed_signal::rail_divider::{RailConductances, RailDivider};

#[test]
fn scaled_and_signed_resistance_mixes_match_exact_operands() -> Result<()> {
    // Decimal arithmetic at 1600 digits, exact input binary64 values,
    // with a single rounding of each expected conductance.
    let cases = [
        [
            0x4024_0000_0000_0000,
            0x403e_0000_0000_0000,
            0x4000_0000_0000_0000,
            0x3fe0_0000_0000_0000,
            0x3f89_9999_9999_999a,
            0x3f89_9999_9999_999a,
        ],
        [
            0xc024_0000_0000_0000,
            0xc03e_0000_0000_0000,
            0x3fb9_9999_9999_999a,
            0x3fd7_ae14_7ae1_47ae,
            0xbfba_0ed1_a400_0af6,
            0xbfc6_2f35_eff2_32d8,
        ],
        [
            0x7fe1_ccf3_85eb_c8a0,
            0x7fe1_ccf3_85eb_c8a0,
            0x4202_a05f_2000_0000,
            0x3fe0_0000_0000_0000,
            0x0000_0000_0001_8b51,
            0x0000_0000_0001_8b51,
        ],
        [
            0x7fe1_ccf3_85eb_c8a0,
            0x7fe1_ccf3_85eb_c8a0,
            0x0007_30d6_7819_e8d2,
            0x3fe0_0000_0000_0000,
            0x3fe0_0000_0000_0000,
            0x3fe0_0000_0000_0000,
        ],
        [
            0x0007_30d6_7819_e8d2,
            0x0007_30d6_7819_e8d2,
            0x3fe0_0000_0000_0000,
            0x3fe0_0000_0000_0000,
            0x7fe1_ccf3_85eb_c8a0,
            0x7fe1_ccf3_85eb_c8a0,
        ],
        [
            0x7fe1_ccf3_85eb_c8a0,
            0x0007_30d6_7819_e8d2,
            0x3ff0_0000_0000_0000,
            0x0000_0000_0000_0001,
            0x0007_30d6_7819_e8d2,
            0x431c_c359_e067_a349,
        ],
        [
            0x3ff0_0000_0000_0000,
            0xbff0_0000_0000_0001,
            0x3ff0_0000_0000_0000,
            0x3fe0_0000_0000_0000,
            0xc330_0000_0000_0000,
            0xc330_0000_0000_0000,
        ],
        [
            0x3ff0_0000_0000_0000,
            0xbff0_0000_0000_0000,
            0x3ff0_0000_0000_0000,
            0x3fdf_ffff_ffff_ffff,
            0xc32f_ffff_ffff_ffff,
            0xc330_0000_0000_0000,
        ],
        [
            0x3ff0_0000_0000_0000,
            0xbff0_0000_0000_0000,
            0x3ff0_0000_0000_0000,
            0x3fe0_0000_0000_0001,
            0x4320_0000_0000_0001,
            0x431f_ffff_ffff_fffe,
        ],
        [
            0x401c_0000_0000_0000,
            0xc008_0000_0000_0000,
            0x3ff0_0000_0000_0000,
            0x3fd3_3333_3333_3333,
            0xc323_3333_3333_3333,
            0xc336_6666_6666_6666,
        ],
        [
            0x54b2_49ad_2594_c37d,
            0x54b2_49ad_2594_c37d,
            0x2f52_f8ac_174d_6123,
            0x3fdf_ffff_ffff_ffff,
            0x31bb_ff2e_e48e_052f,
            0x31bb_ff2e_e48e_0531,
        ],
        [
            0x7fe1_ccf3_85eb_c8a0,
            0x7fe1_ccf3_85eb_c8a0,
            0x0000_0000_0000_0001,
            0x3fe0_0000_0000_0000,
            0x430c_c359_e067_a349,
            0x430c_c359_e067_a349,
        ],
        [
            0x7fe1_ccf3_85eb_c8a0,
            0xbff0_0000_0000_0000,
            0x3ff0_0000_0000_0000,
            0x0007_30d6_7819_e8d2,
            0x8354_08f3_1155_aad4,
            0xc346_4a25_4d25_4433,
        ],
        [
            0x7fe1_ccf3_85eb_c8a0,
            0x0007_30d6_7819_e8d2,
            0x7fe1_ccf3_85eb_c8a0,
            0x0000_0000_0000_0001,
            0x0007_30d6_7819_e8ce,
            0x431c_c359_e067_a339,
        ],
    ];
    for bits in cases {
        let [source, sink, z, fraction, upper, lower] = bits.map(f64::from_bits);
        let result = RailDivider::new(source, sink, z)?.at(fraction)?;
        for (actual, expected) in [(result.upper, upper), (result.lower, lower)] {
            let tolerance = (8. * f64::EPSILON).mul_add(expected.abs(), 2. * f64::from_bits(1));
            assert!(
                (actual - expected).abs() <= tolerance,
                "source={source:e}, sink={sink:e}, z={z:e}, x={fraction:e}: {actual:e} != {expected:e}"
            );
        }
    }
    Ok(())
}

#[test]
fn endpoints_off_network_and_singular_domains_are_explicit() -> Result<()> {
    let material = RailDivider::new(10., 30., f64::from_bits(1))?;
    assert_eq!(material.at(0.)?, RailConductances::new(0., 1. / 30.)?);
    assert_eq!(material.at(1.)?, RailConductances::new(0.1, 0.)?);
    assert!(material.at(0.5).is_err());
    for x in [f64::NAN, f64::INFINITY, -0.01, 1.01] {
        assert!(material.at(x).is_err());
    }
    assert!(RailDivider::new(1., -1., 1.)?.at(0.5).is_err());
    for resistance in [0., f64::NAN, f64::INFINITY, f64::from_bits(1)] {
        assert!(RailDivider::new(resistance, 1., 1.).is_err());
    }
    for z in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(RailDivider::new(1., 1., z).is_err());
    }
    let off = RailConductances::new(1e-13, 5e-12)?;
    assert_eq!(off.thermal_noise()?, [off.upper, off.lower]);
    assert!(RailConductances::new(-1., 1.)?.thermal_noise().is_err());
    Ok(())
}
