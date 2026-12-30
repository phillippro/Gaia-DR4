"""Pages on differential velocities, interacting pairs and the host choice."""
from evidence import *
from current import dyn_examples
from insights import colors_data

def line_page(s):
    L=43.;R=552.
    mid='#476476';ink='#112E42';ocean='#046C72';amber='#A84726';line='#D0E0E1'
    y=s.page('08   /   Line sensitivity','Do the lines of B move together?',
       'An orbital velocity should translate all lines together. We allow a common shift on each of 22 nights, then test for a difference at the published phase of CD−35 2722 B.')
    y=s.section(y+18,'Comparing lines at the 171.112-day phase')
    y=s.para(y,'We use spectra at 1,700 and 1,900 K to label lines by the change in their sensitivity to velocity. The label measures a change in line steepness. Negative values mean a smaller signed amplitude for lines that gain sensitivity.')
    q,w=colors_data()
    t=y+44;axis=lambda v:202+2.25*(80+v)
    for j in range(-80,50,20):
        s.rule(axis(j),t-14,axis(j),t+164,mid if j==0 else line,1.0 if j==0 else .5)
        s.txt(axis(j),t+179,str(j).replace('-','−'),8.5,'Body',mid,'center')
    for j,(a,b)in enumerate(zip(q['rows'],w['rows'])):
        u=t+j*25.1
        s.txt(L,u+3,a['name'],9.65,'Strong' if j in [0,6] else 'Body',ink)
        for m,c,dy in [(a,ocean,-3.5),(b,amber,3.5)]:
            p=m['temperature'];d=m['temperature_sd']
            s.rule(axis(p-d),u+dy,axis(p+d),u+dy,c,1.7)
            s.dot(axis(p),u+dy,3.2,c)
        a0=f"{a['temperature']:.1f} ± {a['temperature_sd']:.1f}".replace('-','−')
        s.txt(R,u+3,a0,9.45,'Strong',ocean,'right')
    for x,c,title in [(L,ocean,'22 nights'),(L+91,amber,'Omit four lows')]:
        s.dot(x+3,t-26,3,c);s.txt(x+11,t-23,title,9.2,'Strong',c)
    s.txt(R,t-23,'22 nights',8.5,'Strong',mid,'right')
    y=s.note(t+191,'m/s per standard deviation of the line score. Bars show one standard error. The clearer pixels have transmission above 97%. The observer model allows spectral residuals fixed to the atmosphere and detector. The next row allows larger residuals.')
    y=s.section(y+15,'Can a genuine shift cause the difference?')
    a=one('cd_color_injections',perturb='velocity');b=one('cd_color_injections',perturb='thermal')
    y=s.para(y,f"A 318 m/s common shift injected into the original sampling produced only {f(a,'temperature'):.2f} m/s on the score. A 100 m/s change with the score produced {f(b,'temperature'):.1f} m/s. The injection checks the specified template. It cannot simulate all types of spectral mismatch.")
    y=s.call(y+14,'The effect depends on wavelength',
      f"Removing the reddest order weakens the difference. When other changes can vary freely in each detector, {q['exceed']} of {q['trials']} deliberately misaligned line labels give a larger standardized effect. These observations do not establish an atmospheric origin.")
    y=s.note(y+11,f"The strongest 10–800 day period of the initial line score is {q['peak']:.2f} days. In {100*q['tail']:.1f}% of independent-noise simulations the maximum is at least as high. The test at the previously fitted phase is more sensitive and subject to selection.")
def double_page(s):
    y=s.page('09   /   Interacting orbits','Can two satellites stay in orbit?',
           'The published velocities can be fit with one eccentric orbit. A second period near 87 days is close to half the longer period. We tested the gravitational effect of this pair around CD−35 2722 B.')
    y=s.section(y+19,'What the two-orbit solution predicts')
    y=s.para(y,'First reproduce the 23 published velocities and residuals [2]. Interpret the 171.45- and 87.35-day orbits as the initial state of three interacting point masses. Adopt a total mass of 31 Jupiter masses and an edge-on view. Reversing the orbital angular momentum of one satellite leaves its isolated velocity fit unchanged.')
    rows=[['Orientation','Outer mass','Inner mass','RV change','Retained']]
    for key,title in [('prograde','Same direction'),('opposite','Opposite')]:
        z=one('cd_archived_dynamics',tier='co',inc=90,plane=key,mass='31.0')
        rows.append([title,digits(f(z,'m_out'),3),digits(f(z,'m_in'),3),digits(f(z,'rms_dv'),1)+' m/s','Yes'if int(z['retained'])else 'No'])
    y=s.table(y+11,[126,106,104,92,71],rows)
    y=s.caption(y,'Masses inferred from the reflex velocities are in Jupiter masses. The change is the root mean square velocity difference at the observed dates when mutual gravity is included. Initial conditions use the first date.')
    y=s.section(y+15,'A finite test of relative orientation')
    z=sorted(get('cd_archived_angle_bins',tier='angle'),key=lambda r:f(r,'min_tilt'))
    assert len(z)==6 and sum(f(r,'n')for r in z)==360
    y=s.para(y,'Changing the angle between the orbital planes gives very different outcomes. A retained pair must reach 1,000 years with two bound orbits still in order, each semimajor axis within 20% of its initial value.')
    a=[f"{int(f(r,'min_tilt'))}–{int(f(r,'max_tilt'))}°"for r in z]
    y=s.table(y+11,[100]+[67]*6,[['Mutual tilt']+a,['Initial states']+[r['n']for r in z],['Retained']+[r['retained']for r in z]],rh=18.5,highlight=(2,))
    y=s.caption(y,'The grid varies orientation at the archived orbital phases. Counts describe this grid. They give neither survival probabilities over the age of the system nor odds for a second satellite.')
    y=s.section(y+16,'Refit the velocities with gravity included')
    a=dyn_examples()
    rows=[['Velocity fit','Outer days','Inner days','Parameters','χ²']]
    for r in a:rows.append([r['label'],digits(r['P'],2),digits(r['Pin'],2),str(int(r['nvar'])),digits(r['chi'],2)])
    y=s.table(y+4,[226,76,76,75,47],rows,rh=19.7,highlight=(1,))
    y=s.caption(y,'Selected fits at fixed jitter, with a free velocity offset. Each paired example also passed the endpoint test after 1,000 years backwards. The wide star, tides and quadrupoles are omitted.')
    y=s.call(y+15,'Why the second period needs more data',
         'The one-orbit example fits at least as well as either circular pair. Allowing two directions of motion keeps a period near 87 days possible. A smaller residual after adding parameters does not establish a detection.')
def alternatives(s):
    y=s.page('14   /   Host tests','Two questions about a short orbit',
         'Which host can accommodate a prescribed displacement? Does either host need an additional body? Changing the prior to answer the first question changes how the evidence should be interpreted.')
    y=s.section(y+17,'Assigning the same relative motion to A or B')
    y=s.para(y,'Sample an orbit from the common allowed range of sky amplitudes and periods. At fixed period the required mass is larger around A. A larger projected velocity can therefore be rejected by stellar spectra. The comparison also uses the absolute stellar motion and any positions of other companions.')
    rows=[['System','A / 0','B / 0','B / A','Range over repeats']]
    for k in ['206893','984','190406']:
        r=one('fleet',hd=k,case='adapt',window='common')
        assert int(r['warn'])==0
        a,b=f(r,'aug_BAlo'),f(r,'aug_BAhi')
        name={'984':'HD 984','206893':'HD 206893','190406':'HR 7672'}[k]
        rows.append([name,digits(f(r,'aug_A'),4),digits(f(r,'aug_B'),3),odds(f(r,'aug_BA')),odds(a)+' – '+odds(b)])
    y=s.table(y+13,[137,72,72,73,150],rows,highlight=(3,))
    y=s.caption(y,'Selected well-sampled direct integrations. The ranges combine the extremes of separate calculations and indicate numerical variation. Spectra of B are included for HD 206893 and HD 984.')
    y=s.call(y+14,'HR 7672 illustrates the distinction',
      'A satellite is much easier to accommodate than the equivalent stellar planet. Yet B/0 is close to one. Little is gained by adding the orbit to the known system.')
    y=s.section(y+19,'Does B spectroscopy change the result?')
    y=s.para(y,'For two more hosts we integrated narrow stellar period ranges and their complement. For each orbit we used the same stellar noise model and a systemic velocity inferred from Gaia. The companion spectra enter only once. Here each host has its own physical mass range.')
    rows=[['System','B / 0 before','B / 0 after','AB / A before','AB / A after']]
    for k in ['4747','72946']:
        r=one('spectrum_alias_joint',hd=k,case='main'if k=='4747'else 'adapt',label='nominal',reference=1)
        rows.append(['HD '+k]+[digits(f(r,a),3)for a in ['before_B0','B0','before_AB_A','AB_A']])
    y=s.table(y+13,[120,93,85,104,97],rows)
    y=s.caption(y,'Before and after refer to adding the velocities of B. Both columns retain stellar radial velocities, Gaia, Hipparcos and relative imaging. Each pair uses the same sky fields.')
    y=s.section(y+16,'A separate check on G 239−25')
    y=s.para(y,'Keck reductions overlap on 41 of 42 exposures. With SOPHIE added, A/0 is 2.38 or 1.11 depending on the Keck reduction. Without SOPHIE both give A/0 near nine. The test for a satellite when a stellar planet is allowed gives AB/A of 0.89 or 0.87 with SOPHIE.')
    y=s.note(y+12,'For this system the dynamical estimate of the secondary mass favors a low-mass star. It provides a test of how adding another instrument changes the host comparison.')

