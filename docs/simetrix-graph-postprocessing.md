# SIMetrix graph and post-processing intent

The prepared plan retains graph expressions and ordered properties separately
from electrical simulation and data retention. Graph analysis selectors are AC,
DC, TRAN, NOISE, and POP; operating point is not a DC sweep. The default selector
covers the graph-producing analysis families. Disabled curves do not apply.

A fixed-probe `probe_measure` post-process command binds by exact user ID within
its source dialect. IDs may be reused across disjoint enabled analysis families.
Ambiguous overlapping IDs and missing IDs are unsupported. Arbitrary scripts
remain unsupported, including when a deck requests only operating point.

`Inactive` is reserved for a graph operation whose applicable analysis is absent
or disabled. Ordinary graph presentation is metadata. Inline measurements and
applicable fixed-probe commands require explicit consumer binding. The legacy
`MeasureSpec` property alone is not a measurement execution request. Consumers
must not interpret graph declarations as `.KEEP` or silently accept active
measurement operations they cannot execute. The plan validator recomputes graph
activity and checks typed declarations against their source statements. The
prepared bundle reader and writer validation use the same contract even for
unsupported scripts, which remain transportable but cannot be executed. The
new typed directive variants require the current manifest version.

The `bind_probe_measurements` API selects an actual root analysis entry and
returns graph and post-process declarations in post-process source order.

## Qualification

An independent SIMetrix Elements 9.40d experiment used a two-resistor divider.
With only OP, the output was 1 V and the AC graph was not created. With AC at
100, 200 and 300 Hz, the output magnitude was 0.5 and the graph acquired its
Gain Margin measurement. Keeping MeasureSpec but removing the post-process
command produced the curve without that measurement. Namespace, exact ID and
ambiguity rules are conservative producer contracts; numerical measurement
formulas and arbitrary scripts are not implemented here.

- [GRAPH reference](https://help.simetrix.co.uk/9.1/simetrix/simulator_reference/topics/commandreference_dot_graph.htm)
- [Plot journals](https://help.simetrix.co.uk/9.2/simplis/ast_02/topics/2_4_6_plot_journals.htm)
- [GRAPH and data retention](https://help.simetrix.co.uk/9.2/simplis/ast_02/topics/2_4_5_the_dot_graph_statement.htm)
