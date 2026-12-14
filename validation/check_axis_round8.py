"""Optional offline browser checks for round eight; requires Playwright."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path


def check(folder, executable=None, screenshots=None):
    from playwright.sync_api import sync_playwright
    folder = Path(folder).resolve()
    with (folder/'axis_optics_history.csv').open() as stream:
        history = list(csv.DictReader(stream))
    with (folder/'axis_constitutive_bounds.csv').open() as stream:
        bounds = list(csv.DictReader(stream))
    with (folder/'axis_phase_certificate.csv').open() as stream:
        certificates = list(csv.DictReader(stream))
    with sync_playwright() as pw:
        args = dict(args=['--no-sandbox'])
        if executable:
            args['executable_path'] = executable
        browser = pw.chromium.launch(**args)
        page = browser.new_page(viewport=dict(width=1440, height=1100))
        errors, requests = [], []
        page.on('pageerror', lambda error: errors.append(str(error)))
        page.on('request', lambda request: requests.append(request.url))
        page.goto((folder/'axis_round8.html').as_uri())
        assert page.title().endswith('正则轴研究 08')
        assert page.locator('#timeline').input_value() == '16'
        for i, row in enumerate(history):
            page.locator('#timeline').evaluate('''(el, value) => {
                el.value=value; el.dispatchEvent(new Event('input', {bubbles:true}));
            }''', str(i))
            assert abs(float(page.locator('#proper').inner_text())-float(row['proper'])) < .51e-6
            assert abs(float(page.locator('#received').inner_text())-float(row['received'])) < .51e-6
            aspect = float(page.locator('#aspect').inner_text().replace('−', '-'))
            assert abs(aspect-float(row['aspect'])) <= 5.1e-5*float(row['aspect'])
            assert page.locator('#frameClock').inner_text().startswith(f'{i+1} / 34')
            assert page.evaluate('cameraPixels.length') == 55
        page.locator('[data-frame="16"]').click()
        for zoom in ('2', '4', '1'):
            page.locator('#zoom').select_option(zoom)
            assert page.evaluate('zoom') == int(zoom)
        page.locator('#front').click()
        before = page.evaluate('[yaw,pitch]')
        box = page.locator('#fermi').bounding_box()
        page.mouse.move(box['x']+box['width']/2, box['y']+box['height']/2)
        page.mouse.down()
        page.mouse.move(box['x']+box['width']/2+30, box['y']+box['height']/2+10)
        page.mouse.up()
        assert page.evaluate('[yaw,pitch]') != before
        page.locator('#oblique').click()
        page.locator('#play').click()
        page.wait_for_function('frame > 16', timeout=3000)
        page.locator('#play').click()
        assert page.locator('#play').inner_text() == '播放'
        page.locator('[data-frame="16"]').click()

        page.locator('#tab-material').click()
        for power in ('0', '.5', '1', '1.5', '2', '2.5'):
            page.locator('#power').select_option(label=str(float(power)).rstrip('0').rstrip('.') if '.' in power else power)
            plane = page.locator('#planeEnergy').inner_text()
            assert (plane == '+∞') == (float(power) >= 2)
            assert float(page.locator('#equilibrium').inner_text().replace('−', '-')) > 0
        for row in bounds:
            if float(row['energy_bound']) != 1 or float(row['moment_bound']) != 1:
                continue
            page.locator('#boundPower').select_option(label=row['power'])
            exponent = float(page.locator('#thicknessFloor sup').inner_text())
            # The displayed analytic bound is rounded downward, never strengthened.
            from math import log
            assert exponent <= float(row['log_explicit_floor'])/log(10)

        page.locator('#tab-quantum').click()
        for coupling in ('0', 'conformal'):
            page.locator('#coupling').select_option(coupling)
            values = page.evaluate('qRows()')
            assert len(values) == 36
            for index in (0, len(values)-1):
                page.locator('#rhoIndex').evaluate('''(el, value) => {
                    el.value=value; el.dispatchEvent(new Event('input', {bubbles:true}));
                }''', str(index))
                for selector, key in [('qEnergy', 'energy'), ('qRadial', 'radial'),
                                      ('qCircle', 'circle'), ('qAzimuthal', 'azimuthal')]:
                    value = float(page.locator('#'+selector).inner_text().replace('−', '-'))
                    assert abs(value-values[index][key]) <= 5.1e-7*abs(values[index][key])+1e-14
        page.locator('#tab-geometry').click()
        for row in certificates:
            page.locator('#degree').select_option(row['degree'])
            text = page.locator('#determinant').inner_text()
            lower, upper = map(Decimal, text.split('[', 1)[1].rstrip(']').split(', '))
            assert lower <= Decimal(row['det_lower']) < Decimal(row['det_upper']) <= upper < 0

        # Four pages remain readable at desktop, mobile, and narrow mobile widths.
        for width in (1440, 375, 320):
            page.set_viewport_size(dict(width=width, height=1000))
            for name in ('optics', 'material', 'quantum', 'geometry'):
                page.locator('#tab-'+name).click()
                assert page.locator('#'+name).is_visible()
                assert page.evaluate('document.documentElement.scrollWidth <= innerWidth+1'), (width, name)
                assert not page.locator('#'+name).inner_text().count('NaN')
                assert page.locator('#'+name+' canvas').count() > 0
        page.locator('#tab-optics').focus()
        page.keyboard.press('ArrowRight')
        assert page.locator('#tab-material').get_attribute('aria-selected') == 'true'
        page.keyboard.press('End')
        assert page.locator('#tab-geometry').get_attribute('aria-selected') == 'true'

        if screenshots:
            screenshots = Path(screenshots)
            screenshots.mkdir(parents=True, exist_ok=True)
            page.set_viewport_size(dict(width=1440, height=1100))
            page.locator('#tab-optics').click()
            page.locator('[data-frame="16"]').click()
            page.screenshot(path=str(screenshots/'axis_round8-preview.png'), full_page=True)
            for name in ('material', 'quantum', 'geometry'):
                page.locator('#tab-'+name).click()
                page.screenshot(path=str(screenshots/('axis_round8-'+name+'.png')), full_page=True)
            page.set_viewport_size(dict(width=375, height=1000))
            page.locator('#tab-optics').click()
            page.screenshot(path=str(screenshots/'axis_round8-mobile.png'), full_page=True)
        assert not errors, errors
        assert all(url.startswith('file:') for url in requests), requests
        browser.close()
    print('Round-eight browser check passed: all 34 optical frames, four tabs, '
          'field controls, certificate rounding, keyboard, 1440/375/320px, no network or JS errors')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path('results'))
    parser.add_argument('--executable')
    parser.add_argument('--screenshots', type=Path)
    args = parser.parse_args()
    check(args.results, args.executable, args.screenshots)
