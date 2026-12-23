from playwright.sync_api import sync_playwright
from pathlib import Path
with sync_playwright() as p:
 b=p.chromium.launch(executable_path=__import__('os').getenv('CHROME') or None,args=['--no-sandbox'])
 a=b.new_page(viewport={'width':1380,'height':960});error=[]
 a.on('pageerror',lambda err:error.append(str(err)))
 a.goto(Path('Gaia_Transit_Explorer.html').resolve().as_uri())
 print('first',a.locator('#name').inner_text(),a.locator('#count').inner_text(),a.locator('#plot').bounding_box())
 a.fill('#q','TOI-1895');a.select_option('#alias','10');print(a.locator('#sum').inner_text());assert '2 个视场点' in a.locator('#sum').inner_text()
 a.screenshot(path='screen.png')
 a.fill('#q','KIC7204722');a.select_option('#alias','1');print(a.locator('#sum').inner_text());assert '2 个轨道周次' in a.locator('#sum').inner_text()
 a.fill('#q','TIC161686293')
 a.locator('#plot').click(position=dict(zip(['x','y'],a.evaluate('points[2]'))));assert '含选作锚点' in a.locator('#sum').inner_text()
 a.set_viewport_size({'width':395,'height':920});a.wait_for_timeout(200);a.screenshot(path='mobile.png',full_page=True)
 print('mobile',a.evaluate('[document.body.scrollWidth,innerWidth]'))
 a.fill('#q','KIC8025222');print(a.locator('#tip').inner_text());a.click('#reset');a.select_option('#pool','search');print(a.locator('#count').inner_text());print('errors',error);assert not error
 b.close()
