#!/usr/bin/env node
// On-demand GUI run. Own a temporary device, and always shut it down/delete it.
import { execFileSync, spawn } from 'node:child_process';
const simctl = (...args) => execFileSync('xcrun', ['simctl', ...args], { encoding: 'utf8' }).trim();
const runtimes = JSON.parse(simctl('list', 'runtimes', '--json')).runtimes;
const runtime = runtimes.find((r) => r.isAvailable && r.name === 'iOS 27.1');
if (!runtime) throw new Error('iOS 27.1 Simulator runtime is not installed');
const types = JSON.parse(simctl('list', 'devicetypes', '--json')).devicetypes;
const type = types.find((t) => t.name.startsWith('iPhone') && (!runtime.supportedDeviceTypes || runtime.supportedDeviceTypes.some((s) => s.identifier === t.identifier)));
if (!type) throw new Error('no compatible iPhone device type');
let device;
try {
  device = simctl('create', `TDA browser checks ${process.pid}`, type.identifier, runtime.identifier);
  console.log(`iOS runtime: ${runtime.name} ${runtime.version} (${runtime.buildversion}); device ${device}`);
  simctl('boot', device);
  await new Promise((resolve, reject) => {
    const boot = spawn('xcrun', ['simctl', 'bootstatus', device, '-b'], { stdio: 'inherit' });
    boot.on('error', reject); boot.on('exit', (code) => code === 0 ? resolve() : reject(new Error(`bootstatus exit ${code}`)));
  });
  // simctl boots Safari without requiring the optional Simulator.app GUI.
  const code = await new Promise((resolve, reject) => {
    const child = spawn(process.execPath, ['test/browser/run.mjs', '--browsers', 'safari,ios', ...process.argv.slice(2)], {
      stdio: 'inherit', env: { ...process.env, TDA_IOS_DEVICE: device }
    });
    child.on('error', reject); child.on('exit', (code) => resolve(code ?? 1));
    for (const signal of ['SIGINT', 'SIGTERM']) process.once(signal, () => child.kill(signal));
  });
  process.exitCode = code;
} finally {
  if (device) {
    try { simctl('shutdown', device); } finally { simctl('delete', device); }
  }
}
