"""Optional browser check of the offline round-six page (requires Playwright)."""
import argparse
import csv
from math import cos, cosh, atan2, sin, sqrt, pi
from pathlib import Path


def check(folder, executable=None, screenshots=None):
    from playwright.sync_api import sync_playwright
    folder = Path(folder).resolve()
    with (folder/'axis_quantum_stress.csv').open() as stream:
        stress_rows = list(csv.DictReader(stream))
    with sync_playwright() as pw:
        options = dict(args=['--no-sandbox'])
        if executable:
            options['executable_path'] = executable
        browser = pw.chromium.launch(**options)
        page = browser.new_page(viewport=dict(width=1280, height=1080))
        errors, requests = [], []
        page.on('pageerror', lambda error: errors.append(str(error)))
        page.on('request', lambda request: requests.append(request.url))
        page.goto((folder/'axis_lab.html').as_uri())
        data = page.evaluate('DATA')
        assert [len(m['frames']) for m in data['materials']] == [132, 130, 130]
        assert page.locator('#minimum').inner_text() == '4.884%'
        assert page.locator('#bondValue').inner_text() == '212 / 216'
        frames = 0
        for k, m in enumerate(data['materials']):
            # Execute the actual JavaScript reconstruction for every saved frame.
            actual = page.evaluate('''k => DATA.materials[k].frames.map(f => {
                const q=points(DATA.materials[k],f), b=beam(f.t);
                return [b, [0,1,2].map(a => Math.sqrt(q.reduce((s,v)=>s+v[a]*v[a],0)/48)),
                    DATA.materials[k].edges.filter(e=>e[2]<0||f.t<e[2]-1e-11).length];
            })''', k)
            for f, (b, axes, live) in zip(m['frames'], actual):
                t = f['t']
                C = sqrt(1+.81/.19*cos(t)**2)
                ci = 1/sqrt(.19)
                tau = atan2(sin(t), ci*cos(t))
                expected = (cos(t), C*cosh(tau)/ci, ci*cos(t)/C)
                assert max(abs(v-w) for v, w in zip(b, expected)) < 1e-12
                assert max(abs(v-w) for v, w in zip(axes, f['ax'])) < 6e-7
                assert live == 216-f['broken']
                frames += 1
            page.locator(f'[data-material="{k}"]').click()
            assert page.locator('#clock').input_value() == str(m['thin'])
            for threshold in ('.01', '.05', '.1', '.2', '.5'):
                page.locator('#threshold').select_option(threshold)
                dwell = next(r for r in m['dwell'] if r[0] == float(threshold))
                assert abs(float(page.locator('#dwellTwo').inner_text())-dwell[2]) <= .50001e-6
                for button in ('release', 'cross', 'thin', 'last'):
                    page.locator('#'+button).click()
                    index = int(page.locator('#clock').input_value())
                    f = m['frames'][index]
                    assert abs(float(page.locator('#timeValue').inner_text())-f['t']) <= .50001e-6
                    assert page.locator('#bondValue').inner_text() == f"{216-f['broken']} / 216"
                    count = sum(v > float(threshold) for v in f['ax'])
                    assert f'材料组可分辨 {count} 个方向' in page.locator('#resolutionText').inner_text()
            # Native range-input event must select a computed frame without interpolation.
            page.locator('#clock').evaluate('(e)=>{e.value=20;e.dispatchEvent(new Event("input"))}')
            assert abs(float(page.locator('#timeValue').inner_text())-m['frames'][20]['t']) < 1e-6
        page.locator('#tab-quantum').click()
        for row in stress_rows:
            r, mu = float(row['r']), float(row['mu'])
            value = page.evaluate('a=>stress(...a)', [r, mu])
            expected = [float(row[key]) for key in ('energy', 'azimuthal', 'radial', 'circle')]
            assert max(abs(v-w) for v, w in zip(value, expected)) < 2e-15
        for mu in ('.5', '1', '2'):
            page.locator('#mu').select_option(mu)
            for radius in (0, 1, 10, 100, 500, 1000):
                page.locator('#radius').evaluate('(e,v)=>{e.value=v;e.dispatchEvent(new Event("input"))}', radius)
                assert float(page.locator('#rValue').inner_text()) == radius/1000
                expected = page.evaluate('a=>stress(...a)[0]', [radius/1000, float(mu)])
                assert abs(float(page.locator('#qEnergy').inner_text())-expected) < .50001e-9
        page.locator('#mu').select_option('1')
        page.locator('#radius').evaluate('(e)=>{e.value=0;e.dispatchEvent(new Event("input"))}')
        for width in (320, 375, 768, 1280):
            page.set_viewport_size(dict(width=width, height=1080))
            for tab in ('matter', 'quantum', 'stability'):
                page.locator('#tab-'+tab).click()
                assert page.evaluate('document.documentElement.scrollWidth<=innerWidth')
                assert page.locator('#'+tab).is_visible()
                assert page.locator('#tab-'+tab).get_attribute('aria-selected') == 'true'
        page.locator('#tab-matter').click()
        page.locator('[data-material="0"]').click()
        page.locator('#threshold').select_option('.05')
        page.locator('#play').click()
        page.wait_for_function('Number(document.getElementById("clock").value)>=2')
        page.locator('#play').click()
        assert page.evaluate('active===0')
        page.locator('#thin').click()
        before = page.evaluate('[az,el]')
        page.locator('#solid').press('ArrowRight')
        assert page.evaluate('az') > before[0]
        page.locator('#oblique').click()
        if screenshots:
            screenshots = Path(screenshots)
            screenshots.mkdir(parents=True, exist_ok=True)
            for tab in ('matter', 'quantum', 'stability'):
                page.locator('#tab-'+tab).click()
                page.screenshot(path=str(screenshots/f'axis_lab_{tab}.png'), full_page=True)
            page.set_viewport_size(dict(width=375, height=812))
            page.locator('#tab-matter').click()
            page.screenshot(path=str(screenshots/'axis_lab_mobile.png'), full_page=True)
        assert not errors, errors
        assert all(url.startswith('file:') for url in requests), requests
        browser.close()
    print(f'Browser check passed: {frames} frames, 60 material threshold/button combinations, '
          '48 stress comparisons, 18 quantum controls, 12 responsive views, playback and rotation; '
          'no page errors or network requests')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, nargs='?', default=Path('results'))
    parser.add_argument('--browser', help='Optional Chromium executable path')
    parser.add_argument('--screenshots', type=Path)
    args = parser.parse_args()
    check(args.folder, args.browser, args.screenshots)
