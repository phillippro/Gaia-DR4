"""Optional integration test for the offline English explorer. Set CHROME to use a system browser."""
from playwright.sync_api import sync_playwright
from pathlib import Path
import os
with sync_playwright() as p:
    b=p.chromium.launch(executable_path=os.getenv('CHROME') or None,args=['--no-sandbox'])
    a=b.new_page(viewport={'width':1380,'height':960})
    errors=[]
    a.on('pageerror',lambda e:errors.append(str(e)))
    a.goto(Path(__file__).with_name('Gaia_Transit_Explorer_EN.html').resolve().as_uri())
    assert a.inner_text('#count')=='17 signals'
    assert a.inner_text('#name')=='TIC 224279805'
    for width in (1380,395):
        a.set_viewport_size({'width':width,'height':920})
        a.wait_for_timeout(150)
        a.fill('#q','TOI-1895')
        a.select_option('#alias','10')
        assert a.inner_text('#sum')=='2 FoV visits · 1 orbital cycle'
        a.fill('#q','KIC7204722')
        a.select_option('#alias','1')
        assert a.inner_text('#sum')=='3 FoV visits · 2 orbital cycles'
        assert a.evaluate('document.body.scrollWidth===innerWidth')
        a.fill('#q','TIC161686293')
        a.locator('#plot').click(position=dict(zip(['x','y'],a.evaluate('points[2]'))))
        assert 'Includes the selected anchor' in a.inner_text('#sum')
        a.fill('#n','2')
        a.locator('#n').blur()
        assert float(a.input_value('#period'))>0
        assert a.evaluate('document.body.scrollWidth===innerWidth')
        a.click('#clear')
        assert a.inner_text('#sum')==''
        a.fill('#q','KIC8025222')
        assert 'No usable G visits' in a.inner_text('#tip')
        a.click('#reset')
        a.select_option('#pool','search')
        assert a.inner_text('#count')=='610 signals'
        a.select_option('#pool','')
        assert a.inner_text('#count')=='840 signals'
        a.click('#reset')
        print(width,'px passed')
    assert not errors,errors
    b.close()
