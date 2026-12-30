The cross sections in ICRU_Nuclear_elastic.dat are not ICRU 63's numbers. (31 December 2026, issues #177 and #241.)

Each one is the sum of the angular table below it, which starts at 5 degrees: a trapezoid over the cosine of the angle, times
2 pi. The other elements' listed values follow that rule within 0.33%. Phosphorus's did not: they were 1.8 to 4.4 times higher,
which is what the same rule gives if it starts at 2.5 degrees. The engine takes the number of collisions from the cross section
and the angles from the table, so it scattered too often. The angular table itself is unchanged.

To make them again from the table:  python3 tests/test_elastic_tables.py --write phosphorus
The old values are in git, in the commit before the one that added this file. ICRU Report 63 itself was not at hand.
