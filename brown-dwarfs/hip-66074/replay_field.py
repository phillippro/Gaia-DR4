"""Run validation with a separate Mac-to-Linux comparison for imported seeds only."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd() / "study"))
import numpy as np
import fits
import validation

def imported(m, full, p, b, pred, field, late, timing):
    complete, use, held = timing
    track, _ = fits.predict(fits.calendar(complete), p, b, fits.TOL)
    linux, external = fits.split_prediction(m, full, track[:, use])
    # Keep the original repeatability test between two local integrations.
    result = fits.controls(m, full, p, b, linux, external, track[:, held], timing)
    diff = abs(linux - pred)
    errors = dict(gaia_mas=diff[:, :m.n].max(), rv_ms=diff[:, m.n:].max(),
                  field_mas=abs(external-field).max(),
                  late_mas=abs(track[:, held]-late).max(initial=0.),
                  ln=abs(m.run(p,b,3,over=linux)-m.run(p,b,3,over=pred)).max())
    print("Mac vs Linux", errors, flush=True)
    assert max(errors[k] for k in ('gaia_mas','field_mas','late_mas')) < .001
    assert errors['rv_ms'] < .001 and errors['ln'] < .01
    return result

def inspect(draws, job, block):
    validation.controls = imported if job['seed'] in (26101,26111,26121) else fits.controls
    print("Replay", job['seed'], flush=True)
    return original(draws, job, block)

original = validation.inspect
validation.inspect = inspect
validation.main()
