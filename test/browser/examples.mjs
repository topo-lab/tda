import assert from 'node:assert/strict';
import { test } from 'node:test';
import { chromium } from 'playwright';
import { serve } from './server.mjs';
import { resolve } from 'node:path';

const phone = { width: 390, height: 844 };
const desktop = { width: 1440, height: 980 };

async function example(path, run) {
  const server = await serve(resolve('.'));
  let browser;
  try {
    browser = await chromium.launch(process.env.CHROME_PATH
      ? { executablePath: process.env.CHROME_PATH } : { channel: 'chrome' });
    const page = await browser.newPage({ viewport: phone, reducedMotion: 'reduce' });
    await page.goto(server.url + path);
    await run(page);
  } finally {
    await browser?.close();
    await server.close();
  }
}

test('validation_results_fit_card', () => example('/demos/wasm_validation_demo.html', async page => {
  const button = page.locator('#runTestBtn:enabled');
  for (let i = 0; i < 2; i++) {
    const old = await page.locator('#simplexTableBody tr').first().elementHandles();
    await button.press('Enter');
    if (old.length) await old[0].waitForElementState('hidden');
    await page.locator('#simplexTableBody tr').nth(3).waitFor();
    assert.deepEqual(await page.locator('#simplexTableBody td:nth-child(2)').allTextContents(), ['5','10','10','4']);
  }
  for (const viewport of [phone, desktop, phone]) {
    await page.setViewportSize(viewport);
    const bad = await page.locator('#simplexTable').evaluate(table => {
      const box = table.closest('.card').getBoundingClientRect();
      const out = [...table.querySelectorAll('th,td')].filter(cell => {
        const r = cell.getBoundingClientRect();
        const text = cell.firstChild;
        if (text?.nodeType === Node.TEXT_NODE) {
          for (const word of text.data.matchAll(/[a-z]+/gi)) {
            const range = document.createRange();
            range.setStart(text, word.index);
            range.setEnd(text, word.index + word[0].length);
            if (range.getClientRects().length > 1) return true;
          }
        }
        return r.left < box.left || r.right > box.right || cell.scrollWidth > cell.clientWidth;
      });
      return out.map(cell => cell.textContent);
    });
    assert.deepEqual(bad, []);
    assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
  }
}));

async function scrub(page, value) {
  const slider = page.locator('#t-slider:enabled');
  await slider.press(value === 1 ? 'End' : 'Home');
  if (value === 0.35) {
    for (let i = 0; i < 3; i++) await slider.press('PageUp');
    for (let i = 0; i < 50; i++) await slider.press('ArrowRight');
  }
  assert.equal(Number(await slider.inputValue()), value);
}

test('barcode_labels_stay_clear', () => example('/examples/review/', async page => {
  await page.waitForSelector('body[data-ready="1"]');
  for (const viewport of [phone, desktop, phone]) {
    await page.setViewportSize(viewport);
    for (const t of [0, 0.35, 1]) {
      await scrub(page, t);
      const hits = await page.locator('.barcode').evaluateAll(svgs => svgs.map(svg => {
        const boxes = [...svg.querySelectorAll('.dim-label')].map(label => label.getBoundingClientRect());
        const bars = [...svg.querySelectorAll('.bar')];
        if (!boxes.length || !bars.length) throw Error('empty barcode');
        return bars.filter(bar => {
          const r = bar.getBoundingClientRect();
          const half = bar.getScreenCTM().d * Number(bar.getAttribute('stroke-width')) / 2;
          return boxes.some(b => r.left < b.right && r.right > b.left && r.top - half < b.bottom && r.bottom + half > b.top);
        }).length;
      }));
      assert.deepEqual(hits, Array(19).fill(0));
    }
  }
}));

async function visit(page, panel, t) {
  await panel.evaluate(node => node.scrollIntoView({ block: 'center', behavior: 'instant' }));
  await page.waitForFunction(({ id, t }) => {
    const section = document.querySelector(`[data-panel="${id}"]`);
    const f = Number(section.dataset.displayMax) * t;
    const prefix = id.endsWith('-wing') ? 'at scale ε = ' : 'f = ';
    return section.querySelector('.params').textContent.endsWith(prefix + f.toPrecision(3))
      && section.dataset.visibleEdges !== undefined;
  }, { id: await panel.getAttribute('data-panel'), t });
  return panel.evaluate(section => ({
    id: section.dataset.panel,
    edges: Number(section.dataset.visibleEdges),
    scale: section.querySelector('.params').textContent,
    cursor: Number(section.querySelector('.cursor').getAttribute('x1')),
    right: section.querySelector('.barcode').viewBox.baseVal.width + section.querySelector('.barcode').viewBox.baseVal.x,
  }));
}

test('linked_panels_after_resize', () => example('/examples/review/', async page => {
  await page.waitForSelector('body[data-ready="1"]');
  const panels = await page.locator('[data-panel]').all();
  assert.equal(panels.length, 19);
  const first = new Map();
  for (const viewport of [phone, desktop, phone]) {
    await page.setViewportSize(viewport);
    for (const t of [0, 0.35, 1]) {
      await scrub(page, t);
      const states = [];
      for (const panel of panels) {
        const state = await visit(page, panel, t);
        assert.ok(Math.abs(state.cursor - t * state.right) <= 0.051, state.id);
        assert.ok(Number.isInteger(state.edges) && state.edges >= 0);
        states.push(state);
      }
      if (t === 1) assert.equal(states[0].edges, 1665);
      if (!first.has(t)) first.set(t, states);
      else assert.deepEqual(states, first.get(t));
    }
  }
}));

test('orbit_returns_home', () => example('/examples/review/', async page => {
  const panel = page.locator('[data-panel="sphere_3d-alpha"]');
  const canvas = panel.locator('canvas');
  // The rounded plot wrapper can change the antialiasing of its corners
  // between screenshots. Compare all RGBA bytes of the plot, including its
  // edges. Read a snapshot so the source context keeps its rasterizer.
  const frame = () => canvas.evaluate(async source => {
    const bitmap = await createImageBitmap(source);
    const { width, height } = bitmap;
    const ctx = new OffscreenCanvas(width, height).getContext('2d');
    ctx.drawImage(bitmap, 0, 0);
    bitmap.close();
    const pixels = ctx.getImageData(0, 0, width, height).data;
    let x = 0, y = 0, count = 0;
    for (let i = 0; i < width * height; i++) {
      if (pixels[i*4] < 35 && pixels[i*4+1] < 45 && pixels[i*4+2] < 60) {
        x += i % width;
        y += Math.floor(i / width);
        count++;
      }
    }
    if (!count) throw Error('no projected points');
    const hash = await crypto.subtle.digest('SHA-256', pixels);
    return { width, height, centre: [x/count, y/count], rgba: Array.from(new Uint8Array(hash)) };
  });
  for (const viewport of [phone, desktop]) {
    await page.setViewportSize(viewport);
    await scrub(page, 0);
    await page.locator('#play:enabled').click();
    await page.waitForFunction(() => Number(document.querySelector('#t-slider').value) > 0);
    await page.locator('#play').click();
    assert.equal(await page.locator('#play').textContent(), 'play');
    await scrub(page, 1);
    await visit(page, panel, 1);
    await canvas.focus();
    await canvas.scrollIntoViewIfNeeded();
    assert.ok(await canvas.isVisible());
    const home = await frame();
    await canvas.press('ArrowRight');
    assert.notDeepEqual((await frame()).rgba, home.rgba);
    await canvas.press('Home');
    assert.deepEqual(await frame(), home);
    const box = await canvas.boundingBox();
    await page.mouse.move(box.x + box.width/2, box.y + box.height/2);
    await page.mouse.down();
    await page.mouse.move(box.x + box.width*0.7, box.y + box.height*0.7, { steps: 4 });
    await page.mouse.up();
    assert.notDeepEqual((await frame()).rgba, home.rgba);
    await canvas.press('Home');
    assert.deepEqual(await frame(), home);
  }
}));
