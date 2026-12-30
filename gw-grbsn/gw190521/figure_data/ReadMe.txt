GW190521 and ZTF19abanrhr. Figure data for the working draft.

fig1.zip through fig4.zip each contain their own ReadMe.txt and the numerical
data for the two panels of the corresponding figure.

tab1.txt is Table 1 before typesetting, with tab-separated ASCII columns.
Read with a tab-delimited text reader. The name column is the model code
and label is the displayed model name. The code 'unrelated' denotes a flare
with free onset. This name carries no classification of the actual flare.
Forecasts withhold both transits of the Gaia visit near day +31.66.

median, q16 and q84 are predictive flux density quantiles (50th, 16th, 84th)
in microjanskys for the Gaia G band, including measurement uncertainty.
tail is dimensionless lower cumulative probability at the measured flux.
dlog, t4 and color are natural-log predictive density differences. Positive
values favor the free-onset flare over this row. dlog uses the nominal error,
t4 replaces the final conditional error with Student t with four degrees of
freedom and the same scale, and color allows an independent transient G
scale uniform on [0.5,1.5]. These diagnostics are conditional on the other
observations and the model choices. They are not odds for a GW association.
