from queries import run
run('cleanq',"select g.source_id,g.ra,g.dec,g.parallax,g.parallax_error,g.tentative_parallax_bias,g.phot_g_mean_mag,g.bp_rp,g.ruwe from gaiadr4.gaia_source as g join gaiadr4.gaia_crf4 as c on g.source_id=c.source_id where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',94.2787658,23.7302172,3.0)) and c.in_crf4='true' and g.ruwe<1.2")
