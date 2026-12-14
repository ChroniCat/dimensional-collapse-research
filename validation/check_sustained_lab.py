"""Real Chromium checks for the offline round-ten research viewer."""
import argparse
from pathlib import Path


def check(folder, executable='/usr/bin/chromium', screenshot=None):
    from playwright.sync_api import sync_playwright
    with sync_playwright() as pw:
        browser=pw.chromium.launch(executable_path=executable,args=['--no-sandbox'])
        page=browser.new_page(viewport=dict(width=1360,height=1000),device_scale_factor=1)
        errors=[];requests=[]
        page.on('pageerror',lambda e:errors.append(str(e)))
        page.on('request',lambda r:requests.append(r.url))
        page.goto((Path(folder).resolve()/'sustained_dimension.html').as_uri())
        assert page.title()=='持续空间降维 · 研究 10'
        assert '永久界已成立' in page.locator('#cGate').inner_text()
        assert page.locator('#cModes').inner_text()=='1'
        assert '严格 > 2' in page.locator('#cExcess').inner_text()
        page.locator('[data-cpreset="0"]').click()
        assert page.locator('#cModes').inner_text()=='7'
        assert page.locator('#cRadius').inner_text()=='100.0000'
        for i in (0,20,100,300,500,604):
            page.locator('#cTime').evaluate('(e,v)=>{e.value=v;e.dispatchEvent(new Event("input"))}',str(i))
            data=page.evaluate('DATA.capture[Number(document.getElementById("cTime").value)]')
            shown=float(page.locator('#cRadius').inner_text())
            assert abs(shown-data['radius_ratio'])<6e-5
        page.locator('[data-cpreset="2000"]').click()
        page.locator('#cEnergy').evaluate('(e)=>{e.value=1;e.dispatchEvent(new Event("input"))}')
        assert int(page.locator('#cModes').inner_text())>1
        page.locator('#cEnergy').evaluate('(e)=>{e.value=-1;e.dispatchEvent(new Event("input"))}')
        assert page.locator('#cModes').inner_text()=='1'
        page.locator('#tab-kasner').click()
        page.locator('#kSlider').evaluate('(e)=>{e.value=e.max;e.dispatchEvent(new Event("input"))}')
        assert page.locator('#kDimension').inner_text()=='2.000000'
        page.locator('#tab-string').click()
        assert page.locator('#sInitialCount').inner_text()=='3.000000'
        assert page.locator('#sFinalCount').inner_text()=='2.000000'
        page.locator('#sProbe').select_option('.3')
        assert float(page.locator('#sFinalCount').inner_text())>2
        page.locator('#sProbe').select_option('.1')
        first=page.locator('#sCoupling').inner_text()
        page.locator('#sTime').evaluate('(e)=>{e.value=20;e.dispatchEvent(new Event("input"))}')
        assert first==page.locator('#sCoupling').inner_text()
        assert '已越过' in page.locator('#sGate').inner_text()
        page.locator('#sSpace').select_option('0')
        assert page.locator('#sCoupling').inner_text()=='1.000e-6'
        for width in (1360,375,320):
            page.set_viewport_size(dict(width=width,height=1000))
            for tab in ('capture','kasner','string'):
                page.locator('#tab-'+tab).click()
                assert page.locator('#'+tab).is_visible()
                assert page.evaluate('document.documentElement.scrollWidth<=innerWidth+1'),(width,tab)
                text=page.locator('#'+tab).inner_text()
                assert 'NaN' not in text and 'undefined' not in text
        page.locator('#tab-capture').focus();page.keyboard.press('End')
        assert page.locator('#tab-string').get_attribute('aria-selected')=='true'
        page.keyboard.press('Home')
        assert page.locator('#tab-capture').get_attribute('aria-selected')=='true'
        if screenshot:
            page.set_viewport_size(dict(width=1360,height=1100))
            page.locator('[data-cpreset="242.4512"]').click()
            page.screenshot(path=str(Path(screenshot).resolve()),full_page=True)
        assert not errors,errors
        assert all(x.startswith('file:') for x in requests),requests
        browser.close()
    print('Chromium passed: all three panels, data controls, probe change, permanent gate, '
          'keyboard, 1360/375/320px, no network or JS errors')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--results',default='results')
    p.add_argument('--executable',default='/usr/bin/chromium');p.add_argument('--screenshot')
    a=p.parse_args();check(a.results,a.executable,a.screenshot)
