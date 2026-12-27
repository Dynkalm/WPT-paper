# Experimental setup and flow

Use the original three photographs from WPT-paper/baseline. Put Setup.png at left (width 0.60 column), tx_antenna.jpg over rx_antenna.jpg at right (width 0.36 column). Remove the corporate feed drawing. The author's confirmation establishes virtual-array sampling.

We formed a virtual transmit array by moving one antenna among 16 positions on a ceiling grid. For each of the 36 receive positions on the floor grid, the vector network analyzer supplied a row of 16 transmission magnitudes. The RF path used a single transmit feed, with no inactive array ports. We assigned successive entries of each row to successive tones in the model. The resulting waveform and its rectified power were computed offline. The measurement contained no rectifier or DC load.

The stored magnitudes span −77.86 to −23.36 dB on a 20 log10 scale. The within-row amplitude ratio ranges from 2.51 to 489.78 (median 67.77). At fixed ceiling we use relative magnitudes. At fixed transmit power we retain the archived scale, subject to uncertainty in the calibration reference planes. The setup cannot diagnose simultaneous element coupling or establish far-field conditions without geometry.

For R1-C10 see VNA_cos.csv and check_profile.py. In the 36-row controlled test the median cosine of MRT and its own SCP endpoint rises from 0.97356 to 0.99733 at −15 and −10 dBm. Corresponding counts ≥0.99 are 5 and 29. Spearman coefficients with dynamic range are −0.352 and −0.371. The same channel shapes give substantially different directional proximity as drive varies.

Cut redundant contents roadmap, extra examples from Appendix C (Table VII, three-basin asymptotic excursions), secondary pair study Table VIII, repeated VNA anecdotes and prose retelling Table V. Preserve the GCD argument and six exact misses. Center the argument on when a second search is worth its cost.
