//! Scalar defaults from ngspice 47 `HSM2setup` (`HiSIM` 2.8.0).
//! Reference revision fa6c2a236507fd440c671de237cad4f49a4e6b68.
//! Conditional rules and source resets are handled separately in the setup routine.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use crate::ParameterValue;

pub(super) static DEFAULTS: &[(u16, ParameterValue)] = &[
    (112, ParameterValue::Integer(0)),             // info
    (40, ParameterValue::Integer(0)),              // corsrd
    (39, ParameterValue::Integer(0)),              // corg
    (29, ParameterValue::Integer(1)),              // coiprv
    (34, ParameterValue::Integer(1)),              // copprv
    (20, ParameterValue::Integer(1)),              // coadov
    (31, ParameterValue::Integer(0)),              // coisub
    (28, ParameterValue::Integer(0)),              // coiigs
    (26, ParameterValue::Integer(0)),              // cogidl
    (33, ParameterValue::Integer(1)),              // coovlp
    (25, ParameterValue::Integer(0)),              // coflick
    (30, ParameterValue::Integer(0)),              // coisti
    (32, ParameterValue::Integer(0)),              // conqs
    (41, ParameterValue::Integer(0)),              // cothrml
    (27, ParameterValue::Integer(0)),              // coign
    (23, ParameterValue::Integer(0)),              // codfm
    (37, ParameterValue::Integer(0)),              // corbnet
    (38, ParameterValue::Integer(1)),              // corecip
    (36, ParameterValue::Integer(0)),              // coqy
    (35, ParameterValue::Integer(1)),              // coqovsm
    (24, ParameterValue::Integer(1)),              // coerrrep
    (22, ParameterValue::Integer(0)),              // codep
    (21, ParameterValue::Integer(1)),              // coddlt
    (438, ParameterValue::Real(10_000_000.0)),     // vmax
    (1, ParameterValue::Real(9.025e-05)),          // bgtmp1
    (2, ParameterValue::Real(1e-07)),              // bgtmp2
    (81, ParameterValue::Real(1.1785)),            // eg0
    (416, ParameterValue::Real(3e-09)),            // tox
    (538, ParameterValue::Real(0.0)),              // xld
    (170, ParameterValue::Real(3e-08)),            // lover
    (46, ParameterValue::Real(10.0)),              // ddltmax
    (430, ParameterValue::Real(0.0)),              // vfbover
    (248, ParameterValue::Real(1e+19)),            // nover
    (545, ParameterValue::Real(0.0)),              // xwd
    (537, ParameterValue::Real(0.0)),              // xl
    (544, ParameterValue::Real(0.0)),              // xw
    (376, ParameterValue::Real(1e-06)),            // saref
    (377, ParameterValue::Real(1e-06)),            // sbref
    (141, ParameterValue::Real(0.0)),              // ll
    (142, ParameterValue::Real(0.0)),              // lld
    (143, ParameterValue::Real(0.0)),              // lln
    (473, ParameterValue::Real(0.0)),              // wl
    (474, ParameterValue::Real(0.0)),              // wl1
    (475, ParameterValue::Real(1.0)),              // wl1p
    (476, ParameterValue::Real(0.0)),              // wl2
    (477, ParameterValue::Real(1.0)),              // wl2p
    (478, ParameterValue::Real(0.0)),              // wld
    (479, ParameterValue::Real(0.0)),              // wln
    (374, ParameterValue::Real(0.0)),              // rsh
    (375, ParameterValue::Real(0.0)),              // rshg
    (539, ParameterValue::Real(1e-08)),            // xqy
    (540, ParameterValue::Real(0.0)),              // xqy1
    (541, ParameterValue::Real(2.0)),              // xqy2
    (366, ParameterValue::Real(0.5)),              // qyrat
    (373, ParameterValue::Real(0.0)),              // rs
    (372, ParameterValue::Real(0.0)),              // rd
    (427, ParameterValue::Real(-1.0)),             // vfbc
    (420, ParameterValue::Real(1.1)),              // vbi
    (254, ParameterValue::Real(5e+17)),            // nsubc
    (428, ParameterValue::Real(0.0)),              // vfbcl
    (429, ParameterValue::Real(1.0)),              // vfbclp
    (276, ParameterValue::Real(1e-08)),            // parl2
    (171, ParameterValue::Real(1.5e-08)),          // lp
    (264, ParameterValue::Real(1e+18)),            // nsubp
    (267, ParameterValue::Real(0.001)),            // nsubpl
    (266, ParameterValue::Real(1.0)),              // nsubpfac
    (265, ParameterValue::Real(0.01)),             // nsubpdlt
    (271, ParameterValue::Real(0.0)),              // nsubpw
    (272, ParameterValue::Real(1.0)),              // nsubpwp
    (383, ParameterValue::Real(1.0)),              // scp1
    (384, ParameterValue::Real(0.0)),              // scp2
    (387, ParameterValue::Real(0.0)),              // scp3
    (378, ParameterValue::Real(1.0)),              // sc1
    (379, ParameterValue::Real(0.0)),              // sc2
    (380, ParameterValue::Real(0.0)),              // sc3
    (382, ParameterValue::Real(0.0)),              // sc4
    (289, ParameterValue::Real(0.0)),              // pgd1
    (290, ParameterValue::Real(0.3)),              // pgd2
    (291, ParameterValue::Real(0.0)),              // pgd4
    (230, ParameterValue::Real(1.0)),              // ndep
    (231, ParameterValue::Real(0.0)),              // ndepl
    (232, ParameterValue::Real(1.0)),              // ndeplp
    (236, ParameterValue::Real(0.0)),              // ndepw
    (237, ParameterValue::Real(1.0)),              // ndepwp
    (240, ParameterValue::Real(0.5)),              // ninv
    (241, ParameterValue::Real(0.0)),              // ninvd
    (242, ParameterValue::Real(0.0)),              // ninvdl
    (243, ParameterValue::Real(1.0)),              // ninvdlp
    (202, ParameterValue::Real(1000.0)),           // muecb0
    (204, ParameterValue::Real(100.0)),            // muecb1
    (206, ParameterValue::Real(0.3)),              // mueph0
    (211, ParameterValue::Real(0.0)),              // muephw
    (218, ParameterValue::Real(1.0)),              // muepwp
    (217, ParameterValue::Real(0.0)),              // muepwd
    (208, ParameterValue::Real(0.0)),              // muephl
    (214, ParameterValue::Real(1.0)),              // mueplp
    (213, ParameterValue::Real(0.0)),              // muepld
    (210, ParameterValue::Real(0.0)),              // muephs
    (216, ParameterValue::Real(1.0)),              // muepsp
    (444, ParameterValue::Real(0.0)),              // vtmp
    (530, ParameterValue::Real(0.0)),              // wvth0
    (221, ParameterValue::Real(2.0)),              // muesr0
    (222, ParameterValue::Real(1e+15)),            // muesr1
    (223, ParameterValue::Real(0.0)),              // muesrl
    (224, ParameterValue::Real(0.0)),              // muesrw
    (228, ParameterValue::Real(1.0)),              // mueswp
    (220, ParameterValue::Real(1.0)),              // mueslp
    (229, ParameterValue::Real(1.5)),              // muetmp
    (394, ParameterValue::Real(10.0)),             // sub1
    (397, ParameterValue::Real(25.0)),             // sub2
    (403, ParameterValue::Real(0.8)),              // svgs
    (399, ParameterValue::Real(0.5)),              // svbs
    (400, ParameterValue::Real(0.0)),              // svbsl
    (402, ParameterValue::Real(0.8)),              // svds
    (391, ParameterValue::Real(3e-08)),            // slg
    (395, ParameterValue::Real(0.0025)),           // sub1l
    (398, ParameterValue::Real(2e-06)),            // sub2l
    (404, ParameterValue::Real(0.0)),              // svgsl
    (405, ParameterValue::Real(1.0)),              // svgslp
    (407, ParameterValue::Real(1.0)),              // svgswp
    (406, ParameterValue::Real(0.0)),              // svgsw
    (401, ParameterValue::Real(1.0)),              // svbslp
    (392, ParameterValue::Real(0.0)),              // slgl
    (393, ParameterValue::Real(1.0)),              // slglp
    (396, ParameterValue::Real(1.0)),              // sub1lp
    (253, ParameterValue::Real(5e+17)),            // nsti
    (516, ParameterValue::Real(0.0)),              // wsti
    (517, ParameterValue::Real(0.0)),              // wstil
    (518, ParameterValue::Real(1.0)),              // wstilp
    (519, ParameterValue::Real(0.0)),              // wstiw
    (520, ParameterValue::Real(1.0)),              // wstiwp
    (388, ParameterValue::Real(0.0)),              // scsti1
    (389, ParameterValue::Real(0.0)),              // scsti2
    (443, ParameterValue::Real(0.0)),              // vthsti
    (424, ParameterValue::Real(0.0)),              // vdsti
    (225, ParameterValue::Real(0.0)),              // muesti1
    (226, ParameterValue::Real(0.0)),              // muesti2
    (227, ParameterValue::Real(1.0)),              // muesti3
    (268, ParameterValue::Real(0.0)),              // nsubpsti1
    (269, ParameterValue::Real(0.0)),              // nsubpsti2
    (270, ParameterValue::Real(1.0)),              // nsubpsti3
    (256, ParameterValue::Real(0.0)),              // nsubcsti1
    (257, ParameterValue::Real(0.0)),              // nsubcsti2
    (258, ParameterValue::Real(1.0)),              // nsubcsti3
    (172, ParameterValue::Real(1e-50)),            // lpext
    (249, ParameterValue::Real(5e+17)),            // npext
    (250, ParameterValue::Real(0.0)),              // npextw
    (251, ParameterValue::Real(1.0)),              // npextwp
    (385, ParameterValue::Real(0.0)),              // scp21
    (386, ParameterValue::Real(0.0)),              // scp22
    (3, ParameterValue::Real(0.0)),                // bs1
    (4, ParameterValue::Real(0.9)),                // bs2
    (417, ParameterValue::Real(2e-07)),            // tpoly
    (6, ParameterValue::Real(0.0)),                // cgbo
    (113, ParameterValue::Real(5e-07)),            // js0
    (114, ParameterValue::Real(0.0)),              // js0sw
    (244, ParameterValue::Real(1.0)),              // nj
    (245, ParameterValue::Real(1.0)),              // njsw
    (542, ParameterValue::Real(2.0)),              // xti
    (12, ParameterValue::Real(0.0005)),            // cj
    (13, ParameterValue::Real(5e-10)),             // cjsw
    (14, ParameterValue::Real(5e-10)),             // cjswg
    (198, ParameterValue::Real(0.5)),              // mj
    (199, ParameterValue::Real(0.33)),             // mjsw
    (200, ParameterValue::Real(0.33)),             // mjswg
    (277, ParameterValue::Real(1.0)),              // pb
    (280, ParameterValue::Real(1.0)),              // pbsw
    (281, ParameterValue::Real(1.0)),              // pbswg
    (408, ParameterValue::Real(0.0)),              // tcjbd
    (411, ParameterValue::Real(0.0)),              // tcjbs
    (409, ParameterValue::Real(0.0)),              // tcjbdsw
    (412, ParameterValue::Real(0.0)),              // tcjbssw
    (410, ParameterValue::Real(0.0)),              // tcjbdswg
    (413, ParameterValue::Real(0.0)),              // tcjbsswg
    (543, ParameterValue::Real(0.0)),              // xti2
    (9, ParameterValue::Real(0.0)),                // cisb
    (43, ParameterValue::Real(0.0)),               // cvb
    (42, ParameterValue::Real(0.0)),               // ctemp
    (10, ParameterValue::Real(0.0)),               // cisbk
    (44, ParameterValue::Real(0.0)),               // cvbk
    (77, ParameterValue::Real(0.0)),               // divx
    (15, ParameterValue::Real(0.7)),               // clm1
    (16, ParameterValue::Real(2.0)),               // clm2
    (17, ParameterValue::Real(1.0)),               // clm3
    (18, ParameterValue::Real(1.0)),               // clm5
    (19, ParameterValue::Real(0.0)),               // clm6
    (439, ParameterValue::Real(0.3)),              // vover
    (440, ParameterValue::Real(0.3)),              // voverp
    (458, ParameterValue::Real(0.0)),              // wfc
    (259, ParameterValue::Real(0.0)),              // nsubcw
    (261, ParameterValue::Real(1.0)),              // nsubcwp
    (255, ParameterValue::Real(5e+18)),            // nsubcmax
    (363, ParameterValue::Real(0.0)),              // qme1
    (364, ParameterValue::Real(2.0)),              // qme2
    (365, ParameterValue::Real(0.0)),              // qme3
    (441, ParameterValue::Real(0.0)),              // vovers
    (442, ParameterValue::Real(0.0)),              // voversp
    (88, ParameterValue::Real(2.0)),               // gidl1
    (89, ParameterValue::Real(30_000_000.0)),      // gidl2
    (90, ParameterValue::Real(0.9)),               // gidl3
    (91, ParameterValue::Real(0.0)),               // gidl4
    (92, ParameterValue::Real(0.2)),               // gidl5
    (93, ParameterValue::Real(0.0)),               // gidl6
    (94, ParameterValue::Real(1.0)),               // gidl7
    (95, ParameterValue::Real(50.0)),              // gleak1
    (96, ParameterValue::Real(10_000_000.0)),      // gleak2
    (97, ParameterValue::Real(0.06)),              // gleak3
    (98, ParameterValue::Real(4.0)),               // gleak4
    (99, ParameterValue::Real(7500.0)),            // gleak5
    (100, ParameterValue::Real(0.25)),             // gleak6
    (101, ParameterValue::Real(1e-06)),            // gleak7
    (105, ParameterValue::Real(1e-15)),            // glksd1
    (106, ParameterValue::Real(5_000_000.0)),      // glksd2
    (107, ParameterValue::Real(-5_000_000.0)),     // glksd3
    (102, ParameterValue::Real(5e-16)),            // glkb1
    (103, ParameterValue::Real(1.0)),              // glkb2
    (104, ParameterValue::Real(0.0)),              // glkb3
    (82, ParameterValue::Real(0.0)),               // egig
    (110, ParameterValue::Real(0.0)),              // igtemp2
    (111, ParameterValue::Real(0.0)),              // igtemp3
    (445, ParameterValue::Real(0.02)),             // vzadd0
    (362, ParameterValue::Real(0.02)),             // pzadd0
    (239, ParameterValue::Real(10_000_000_000.0)), // nftrp
    (238, ParameterValue::Real(1e-19)),            // nfalp
    (83, ParameterValue::Real(1.0)),               // falph
    (11, ParameterValue::Real(0.0)),               // cit
    (115, ParameterValue::Real(3.9)),              // kappa
    (8, ParameterValue::Real(0.0)),                // cgso
    (7, ParameterValue::Real(0.0)),                // cgdo
    (423, ParameterValue::Real(0.0006)),           // vdiffj
    (78, ParameterValue::Real(1e-10)),             // dly1
    (79, ParameterValue::Real(0.7)),               // dly2
    (80, ParameterValue::Real(8e-07)),             // dly3
    (415, ParameterValue::Real(27.0)),             // tnom
    (275, ParameterValue::Real(2.1e-07)),          // ovslp
    (274, ParameterValue::Real(0.6)),              // ovmag
    (84, ParameterValue::Real(1e-12)),             // gbmin
    (368, ParameterValue::Real(50.0)),             // rbpb
    (369, ParameterValue::Real(50.0)),             // rbpd
    (370, ParameterValue::Real(50.0)),             // rbps
    (367, ParameterValue::Real(50.0)),             // rbdb
    (371, ParameterValue::Real(50.0)),             // rbsb
    (108, ParameterValue::Real(0.0)),              // ibpc1
    (109, ParameterValue::Real(0.0)),              // ibpc2
    (201, ParameterValue::Real(-0.3)),             // mphdfm
    (349, ParameterValue::Real(0.0)),              // ptl
    (351, ParameterValue::Real(3.5)),              // ptp
    (346, ParameterValue::Real(0.0)),              // pt2
    (350, ParameterValue::Real(1.0)),              // ptlp
    (85, ParameterValue::Real(0.0)),               // gdl
    (87, ParameterValue::Real(0.0)),               // gdlp
    (86, ParameterValue::Real(0.0)),               // gdld
    (347, ParameterValue::Real(0.0)),              // pt4
    (348, ParameterValue::Real(1.0)),              // pt4p
    (209, ParameterValue::Real(0.0)),              // muephl2
    (215, ParameterValue::Real(1.0)),              // mueplp2
    (260, ParameterValue::Real(0.0)),              // nsubcw2
    (262, ParameterValue::Real(1.0)),              // nsubcwp2
    (212, ParameterValue::Real(0.0)),              // muephw2
    (219, ParameterValue::Real(1.0)),              // muepwp2
    (455, ParameterValue::Real(0.0)),              // web
    (456, ParameterValue::Real(0.0)),              // wec
    (263, ParameterValue::Real(0.0)),              // nsubcwpe
    (252, ParameterValue::Real(0.0)),              // npextwpe
    (273, ParameterValue::Real(0.0)),              // nsubpwpe
    (381, ParameterValue::Real(0.0)),              // sc3vbs
    (5, ParameterValue::Real(0.0)),                // byptol
    (203, ParameterValue::Real(0.0)),              // muecb0lp
    (205, ParameterValue::Real(0.0)),              // muecb1lp
    (233, ParameterValue::Real(1e+17)),            // ndepm
    (234, ParameterValue::Real(0.0)),              // ndepml
    (235, ParameterValue::Real(1.0)),              // ndepmlp
    (414, ParameterValue::Real(2e-07)),            // tndep
    (50, ParameterValue::Real(0.5)),               // depleak
    (51, ParameterValue::Real(0.0)),               // depleakl
    (52, ParameterValue::Real(1.0)),               // depleaklp
    (49, ParameterValue::Real(0.0)),               // depeta
    (53, ParameterValue::Real(1000.0)),            // depmue0
    (54, ParameterValue::Real(0.0)),               // depmue0l
    (55, ParameterValue::Real(1.0)),               // depmue0lp
    (56, ParameterValue::Real(0.0)),               // depmue1
    (57, ParameterValue::Real(0.0)),               // depmue1l
    (58, ParameterValue::Real(1.0)),               // depmue1lp
    (59, ParameterValue::Real(100.0)),             // depmueback0
    (60, ParameterValue::Real(0.0)),               // depmueback0l
    (61, ParameterValue::Real(1.0)),               // depmueback0lp
    (62, ParameterValue::Real(0.0)),               // depmueback1
    (63, ParameterValue::Real(0.0)),               // depmueback1l
    (64, ParameterValue::Real(1.0)),               // depmueback1lp
    (65, ParameterValue::Real(0.3)),               // depmueph0
    (66, ParameterValue::Real(5000.0)),            // depmueph1
    (74, ParameterValue::Real(30_000_000.0)),      // depvmax
    (75, ParameterValue::Real(0.0)),               // depvmaxl
    (76, ParameterValue::Real(1.0)),               // depvmaxlp
    (68, ParameterValue::Real(2.0)),               // depvdsef1
    (69, ParameterValue::Real(0.0)),               // depvdsef1l
    (70, ParameterValue::Real(1.0)),               // depvdsef1lp
    (71, ParameterValue::Real(0.5)),               // depvdsef2
    (72, ParameterValue::Real(0.0)),               // depvdsef2l
    (73, ParameterValue::Real(1.0)),               // depvdsef2lp
    (48, ParameterValue::Real(1.0)),               // depbb
    (67, ParameterValue::Real(1.5)),               // depmuetmp
    (146, ParameterValue::Real(0.0)),              // lmin
    (145, ParameterValue::Real(1.0)),              // lmax
    (482, ParameterValue::Real(0.0)),              // wmin
    (481, ParameterValue::Real(1.0)),              // wmax
    (118, ParameterValue::Real(1.0)),              // lbinn
    (448, ParameterValue::Real(1.0)),              // wbinn
    (191, ParameterValue::Real(0.0)),              // lvmax
    (116, ParameterValue::Real(0.0)),              // lbgtmp1
    (117, ParameterValue::Real(0.0)),              // lbgtmp2
    (125, ParameterValue::Real(0.0)),              // leg0
    (144, ParameterValue::Real(0.0)),              // llover
    (190, ParameterValue::Real(0.0)),              // lvfbover
    (160, ParameterValue::Real(0.0)),              // lnover
    (195, ParameterValue::Real(0.0)),              // lwl2
    (189, ParameterValue::Real(0.0)),              // lvfbc
    (162, ParameterValue::Real(0.0)),              // lnsubc
    (166, ParameterValue::Real(0.0)),              // lnsubp
    (178, ParameterValue::Real(0.0)),              // lscp1
    (179, ParameterValue::Real(0.0)),              // lscp2
    (180, ParameterValue::Real(0.0)),              // lscp3
    (174, ParameterValue::Real(0.0)),              // lsc1
    (175, ParameterValue::Real(0.0)),              // lsc2
    (176, ParameterValue::Real(0.0)),              // lsc3
    (177, ParameterValue::Real(0.0)),              // lsc4
    (173, ParameterValue::Real(0.0)),              // lpgd1
    (155, ParameterValue::Real(0.0)),              // lndep
    (158, ParameterValue::Real(0.0)),              // lninv
    (147, ParameterValue::Real(0.0)),              // lmuecb0
    (148, ParameterValue::Real(0.0)),              // lmuecb1
    (149, ParameterValue::Real(0.0)),              // lmueph1
    (193, ParameterValue::Real(0.0)),              // lvtmp
    (197, ParameterValue::Real(0.0)),              // lwvth0
    (150, ParameterValue::Real(0.0)),              // lmuesr1
    (154, ParameterValue::Real(0.0)),              // lmuetmp
    (183, ParameterValue::Real(0.0)),              // lsub1
    (184, ParameterValue::Real(0.0)),              // lsub2
    (186, ParameterValue::Real(0.0)),              // lsvds
    (185, ParameterValue::Real(0.0)),              // lsvbs
    (187, ParameterValue::Real(0.0)),              // lsvgs
    (161, ParameterValue::Real(0.0)),              // lnsti
    (196, ParameterValue::Real(0.0)),              // lwsti
    (181, ParameterValue::Real(0.0)),              // lscsti1
    (182, ParameterValue::Real(0.0)),              // lscsti2
    (192, ParameterValue::Real(0.0)),              // lvthsti
    (151, ParameterValue::Real(0.0)),              // lmuesti1
    (152, ParameterValue::Real(0.0)),              // lmuesti2
    (153, ParameterValue::Real(0.0)),              // lmuesti3
    (167, ParameterValue::Real(0.0)),              // lnsubpsti1
    (168, ParameterValue::Real(0.0)),              // lnsubpsti2
    (169, ParameterValue::Real(0.0)),              // lnsubpsti3
    (163, ParameterValue::Real(0.0)),              // lnsubcsti1
    (164, ParameterValue::Real(0.0)),              // lnsubcsti2
    (165, ParameterValue::Real(0.0)),              // lnsubcsti3
    (120, ParameterValue::Real(0.0)),              // lcgso
    (119, ParameterValue::Real(0.0)),              // lcgdo
    (139, ParameterValue::Real(0.0)),              // ljs0
    (140, ParameterValue::Real(0.0)),              // ljs0sw
    (159, ParameterValue::Real(0.0)),              // lnj
    (121, ParameterValue::Real(0.0)),              // lcisbk
    (122, ParameterValue::Real(0.0)),              // lclm1
    (123, ParameterValue::Real(0.0)),              // lclm2
    (124, ParameterValue::Real(0.0)),              // lclm3
    (194, ParameterValue::Real(0.0)),              // lwfc
    (127, ParameterValue::Real(0.0)),              // lgidl1
    (128, ParameterValue::Real(0.0)),              // lgidl2
    (129, ParameterValue::Real(0.0)),              // lgleak1
    (130, ParameterValue::Real(0.0)),              // lgleak2
    (131, ParameterValue::Real(0.0)),              // lgleak3
    (132, ParameterValue::Real(0.0)),              // lgleak6
    (135, ParameterValue::Real(0.0)),              // lglksd1
    (136, ParameterValue::Real(0.0)),              // lglksd2
    (133, ParameterValue::Real(0.0)),              // lglkb1
    (134, ParameterValue::Real(0.0)),              // lglkb2
    (157, ParameterValue::Real(0.0)),              // lnftrp
    (156, ParameterValue::Real(0.0)),              // lnfalp
    (188, ParameterValue::Real(0.0)),              // lvdiffj
    (137, ParameterValue::Real(0.0)),              // libpc1
    (138, ParameterValue::Real(0.0)),              // libpc2
    (529, ParameterValue::Real(0.0)),              // wvmax
    (446, ParameterValue::Real(0.0)),              // wbgtmp1
    (447, ParameterValue::Real(0.0)),              // wbgtmp2
    (457, ParameterValue::Real(0.0)),              // weg0
    (480, ParameterValue::Real(0.0)),              // wlover
    (528, ParameterValue::Real(0.0)),              // wvfbover
    (496, ParameterValue::Real(0.0)),              // wnover
    (534, ParameterValue::Real(0.0)),              // wwl2
    (527, ParameterValue::Real(0.0)),              // wvfbc
    (498, ParameterValue::Real(0.0)),              // wnsubc
    (502, ParameterValue::Real(0.0)),              // wnsubp
    (511, ParameterValue::Real(0.0)),              // wscp1
    (512, ParameterValue::Real(0.0)),              // wscp2
    (513, ParameterValue::Real(0.0)),              // wscp3
    (507, ParameterValue::Real(0.0)),              // wsc1
    (508, ParameterValue::Real(0.0)),              // wsc2
    (509, ParameterValue::Real(0.0)),              // wsc3
    (510, ParameterValue::Real(0.0)),              // wsc4
    (506, ParameterValue::Real(0.0)),              // wpgd1
    (491, ParameterValue::Real(0.0)),              // wndep
    (494, ParameterValue::Real(0.0)),              // wninv
    (483, ParameterValue::Real(0.0)),              // wmuecb0
    (484, ParameterValue::Real(0.0)),              // wmuecb1
    (485, ParameterValue::Real(0.0)),              // wmueph1
    (532, ParameterValue::Real(0.0)),              // wvtmp
    (536, ParameterValue::Real(0.0)),              // wwvth0
    (486, ParameterValue::Real(0.0)),              // wmuesr1
    (490, ParameterValue::Real(0.0)),              // wmuetmp
    (521, ParameterValue::Real(0.0)),              // wsub1
    (522, ParameterValue::Real(0.0)),              // wsub2
    (524, ParameterValue::Real(0.0)),              // wsvds
    (523, ParameterValue::Real(0.0)),              // wsvbs
    (525, ParameterValue::Real(0.0)),              // wsvgs
    (497, ParameterValue::Real(0.0)),              // wnsti
    (535, ParameterValue::Real(0.0)),              // wwsti
    (514, ParameterValue::Real(0.0)),              // wscsti1
    (515, ParameterValue::Real(0.0)),              // wscsti2
    (531, ParameterValue::Real(0.0)),              // wvthsti
    (487, ParameterValue::Real(0.0)),              // wmuesti1
    (488, ParameterValue::Real(0.0)),              // wmuesti2
    (489, ParameterValue::Real(0.0)),              // wmuesti3
    (503, ParameterValue::Real(0.0)),              // wnsubpsti1
    (504, ParameterValue::Real(0.0)),              // wnsubpsti2
    (505, ParameterValue::Real(0.0)),              // wnsubpsti3
    (499, ParameterValue::Real(0.0)),              // wnsubcsti1
    (500, ParameterValue::Real(0.0)),              // wnsubcsti2
    (501, ParameterValue::Real(0.0)),              // wnsubcsti3
    (450, ParameterValue::Real(0.0)),              // wcgso
    (449, ParameterValue::Real(0.0)),              // wcgdo
    (471, ParameterValue::Real(0.0)),              // wjs0
    (472, ParameterValue::Real(0.0)),              // wjs0sw
    (495, ParameterValue::Real(0.0)),              // wnj
    (451, ParameterValue::Real(0.0)),              // wcisbk
    (452, ParameterValue::Real(0.0)),              // wclm1
    (453, ParameterValue::Real(0.0)),              // wclm2
    (454, ParameterValue::Real(0.0)),              // wclm3
    (533, ParameterValue::Real(0.0)),              // wwfc
    (459, ParameterValue::Real(0.0)),              // wgidl1
    (460, ParameterValue::Real(0.0)),              // wgidl2
    (461, ParameterValue::Real(0.0)),              // wgleak1
    (462, ParameterValue::Real(0.0)),              // wgleak2
    (463, ParameterValue::Real(0.0)),              // wgleak3
    (464, ParameterValue::Real(0.0)),              // wgleak6
    (467, ParameterValue::Real(0.0)),              // wglksd1
    (468, ParameterValue::Real(0.0)),              // wglksd2
    (465, ParameterValue::Real(0.0)),              // wglkb1
    (466, ParameterValue::Real(0.0)),              // wglkb2
    (493, ParameterValue::Real(0.0)),              // wnftrp
    (492, ParameterValue::Real(0.0)),              // wnfalp
    (526, ParameterValue::Real(0.0)),              // wvdiffj
    (469, ParameterValue::Real(0.0)),              // wibpc1
    (470, ParameterValue::Real(0.0)),              // wibpc2
    (355, ParameterValue::Real(0.0)),              // pvmax
    (278, ParameterValue::Real(0.0)),              // pbgtmp1
    (279, ParameterValue::Real(0.0)),              // pbgtmp2
    (288, ParameterValue::Real(0.0)),              // peg0
    (306, ParameterValue::Real(0.0)),              // plover
    (354, ParameterValue::Real(0.0)),              // pvfbover
    (321, ParameterValue::Real(0.0)),              // pnover
    (359, ParameterValue::Real(0.0)),              // pwl2
    (353, ParameterValue::Real(0.0)),              // pvfbc
    (323, ParameterValue::Real(0.0)),              // pnsubc
    (327, ParameterValue::Real(0.0)),              // pnsubp
    (336, ParameterValue::Real(0.0)),              // pscp1
    (337, ParameterValue::Real(0.0)),              // pscp2
    (338, ParameterValue::Real(0.0)),              // pscp3
    (332, ParameterValue::Real(0.0)),              // psc1
    (333, ParameterValue::Real(0.0)),              // psc2
    (334, ParameterValue::Real(0.0)),              // psc3
    (335, ParameterValue::Real(0.0)),              // psc4
    (331, ParameterValue::Real(0.0)),              // ppgd1
    (316, ParameterValue::Real(0.0)),              // pndep
    (319, ParameterValue::Real(0.0)),              // pninv
    (308, ParameterValue::Real(0.0)),              // pmuecb0
    (309, ParameterValue::Real(0.0)),              // pmuecb1
    (310, ParameterValue::Real(0.0)),              // pmueph1
    (357, ParameterValue::Real(0.0)),              // pvtmp
    (361, ParameterValue::Real(0.0)),              // pwvth0
    (311, ParameterValue::Real(0.0)),              // pmuesr1
    (315, ParameterValue::Real(0.0)),              // pmuetmp
    (341, ParameterValue::Real(0.0)),              // psub1
    (342, ParameterValue::Real(0.0)),              // psub2
    (344, ParameterValue::Real(0.0)),              // psvds
    (343, ParameterValue::Real(0.0)),              // psvbs
    (345, ParameterValue::Real(0.0)),              // psvgs
    (322, ParameterValue::Real(0.0)),              // pnsti
    (360, ParameterValue::Real(0.0)),              // pwsti
    (339, ParameterValue::Real(0.0)),              // pscsti1
    (340, ParameterValue::Real(0.0)),              // pscsti2
    (356, ParameterValue::Real(0.0)),              // pvthsti
    (312, ParameterValue::Real(0.0)),              // pmuesti1
    (313, ParameterValue::Real(0.0)),              // pmuesti2
    (314, ParameterValue::Real(0.0)),              // pmuesti3
    (328, ParameterValue::Real(0.0)),              // pnsubpsti1
    (329, ParameterValue::Real(0.0)),              // pnsubpsti2
    (330, ParameterValue::Real(0.0)),              // pnsubpsti3
    (324, ParameterValue::Real(0.0)),              // pnsubcsti1
    (325, ParameterValue::Real(0.0)),              // pnsubcsti2
    (326, ParameterValue::Real(0.0)),              // pnsubcsti3
    (283, ParameterValue::Real(0.0)),              // pcgso
    (282, ParameterValue::Real(0.0)),              // pcgdo
    (304, ParameterValue::Real(0.0)),              // pjs0
    (305, ParameterValue::Real(0.0)),              // pjs0sw
    (320, ParameterValue::Real(0.0)),              // pnj
    (284, ParameterValue::Real(0.0)),              // pcisbk
    (285, ParameterValue::Real(0.0)),              // pclm1
    (286, ParameterValue::Real(0.0)),              // pclm2
    (287, ParameterValue::Real(0.0)),              // pclm3
    (358, ParameterValue::Real(0.0)),              // pwfc
    (292, ParameterValue::Real(0.0)),              // pgidl1
    (293, ParameterValue::Real(0.0)),              // pgidl2
    (294, ParameterValue::Real(0.0)),              // pgleak1
    (295, ParameterValue::Real(0.0)),              // pgleak2
    (296, ParameterValue::Real(0.0)),              // pgleak3
    (297, ParameterValue::Real(0.0)),              // pgleak6
    (300, ParameterValue::Real(0.0)),              // pglksd1
    (301, ParameterValue::Real(0.0)),              // pglksd2
    (298, ParameterValue::Real(0.0)),              // pglkb1
    (299, ParameterValue::Real(0.0)),              // pglkb2
    (318, ParameterValue::Real(0.0)),              // pnftrp
    (317, ParameterValue::Real(0.0)),              // pnfalp
    (352, ParameterValue::Real(0.0)),              // pvdiffj
    (302, ParameterValue::Real(0.0)),              // pibpc1
    (303, ParameterValue::Real(0.0)),              // pibpc2
    (419, ParameterValue::Real(1e99)),             // vbd_max
    (418, ParameterValue::Real(1e99)),             // vbdr_max
    (422, ParameterValue::Real(1e99)),             // vbs_max
    (421, ParameterValue::Real(1e99)),             // vbsr_max
    (425, ParameterValue::Real(1e99)),             // vds_max
    (432, ParameterValue::Real(1e99)),             // vgb_max
    (431, ParameterValue::Real(1e99)),             // vgbr_max
    (434, ParameterValue::Real(1e99)),             // vgd_max
    (433, ParameterValue::Real(1e99)),             // vgdr_max
    (437, ParameterValue::Real(1e99)),             // vgs_max
    (436, ParameterValue::Real(1e99)),             // vgsr_max
];

// Base, length, width and cross-term canonical slots in source order.
pub(super) const BINNING: &[[u16; 4]] = &[
    [438, 191, 529, 355], // vmax
    [1, 116, 446, 278],   // bgtmp1
    [2, 117, 447, 279],   // bgtmp2
    [81, 125, 457, 288],  // eg0
    [170, 144, 480, 306], // lover
    [430, 190, 528, 354], // vfbover
    [248, 160, 496, 321], // nover
    [476, 195, 534, 359], // wl2
    [427, 189, 527, 353], // vfbc
    [254, 162, 498, 323], // nsubc
    [264, 166, 502, 327], // nsubp
    [383, 178, 511, 336], // scp1
    [384, 179, 512, 337], // scp2
    [387, 180, 513, 338], // scp3
    [378, 174, 507, 332], // sc1
    [379, 175, 508, 333], // sc2
    [380, 176, 509, 334], // sc3
    [382, 177, 510, 335], // sc4
    [289, 173, 506, 331], // pgd1
    [230, 155, 491, 316], // ndep
    [240, 158, 494, 319], // ninv
    [202, 147, 483, 308], // muecb0
    [204, 148, 484, 309], // muecb1
    [207, 149, 485, 310], // mueph1
    [444, 193, 532, 357], // vtmp
    [530, 197, 536, 361], // wvth0
    [222, 150, 486, 311], // muesr1
    [229, 154, 490, 315], // muetmp
    [394, 183, 521, 341], // sub1
    [397, 184, 522, 342], // sub2
    [402, 186, 524, 344], // svds
    [399, 185, 523, 343], // svbs
    [403, 187, 525, 345], // svgs
    [253, 161, 497, 322], // nsti
    [516, 196, 535, 360], // wsti
    [388, 181, 514, 339], // scsti1
    [389, 182, 515, 340], // scsti2
    [443, 192, 531, 356], // vthsti
    [225, 151, 487, 312], // muesti1
    [226, 152, 488, 313], // muesti2
    [227, 153, 489, 314], // muesti3
    [268, 167, 503, 328], // nsubpsti1
    [269, 168, 504, 329], // nsubpsti2
    [270, 169, 505, 330], // nsubpsti3
    [256, 163, 499, 324], // nsubcsti1
    [257, 164, 500, 325], // nsubcsti2
    [258, 165, 501, 326], // nsubcsti3
    [8, 120, 450, 283],   // cgso
    [7, 119, 449, 282],   // cgdo
    [113, 139, 471, 304], // js0
    [114, 140, 472, 305], // js0sw
    [244, 159, 495, 320], // nj
    [10, 121, 451, 284],  // cisbk
    [15, 122, 452, 285],  // clm1
    [16, 123, 453, 286],  // clm2
    [17, 124, 454, 287],  // clm3
    [458, 194, 533, 358], // wfc
    [88, 127, 459, 292],  // gidl1
    [89, 128, 460, 293],  // gidl2
    [95, 129, 461, 294],  // gleak1
    [96, 130, 462, 295],  // gleak2
    [97, 131, 463, 296],  // gleak3
    [100, 132, 464, 297], // gleak6
    [105, 135, 467, 300], // glksd1
    [106, 136, 468, 301], // glksd2
    [102, 133, 465, 298], // glkb1
    [103, 134, 466, 299], // glkb2
    [239, 157, 493, 318], // nftrp
    [238, 156, 492, 317], // nfalp
    [423, 188, 526, 352], // vdiffj
    [108, 137, 469, 302], // ibpc1
    [109, 138, 470, 303], // ibpc2
];
