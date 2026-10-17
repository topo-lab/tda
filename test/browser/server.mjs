/**
 * A static file server on 127.0.0.1 for the browser tests. It logs what it
 * served (path, status, content type, and for .wasm the SHA-256 of the
 * body), so the runner can check that the wasm files were found.
 */
import { createServer } from 'node:http';
import { createHash } from 'node:crypto';
import { readFile, stat } from 'node:fs/promises';
import { extname, join, normalize, sep } from 'node:path';

const TYPES = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.mjs': 'text/javascript; charset=utf-8',
  '.json': 'application/json',
  '.wasm': 'application/wasm',
  '.css': 'text/css; charset=utf-8',
  '.map': 'application/json'
};

/** Serves `root`; `wasmType` is the Content-Type of .wasm files. Resolves { url, log, close }. */
export async function serve(root, { wasmType = 'application/wasm' } = {}) {
  const log = [];
  let pending;
  const waitForResult = (timeout) => new Promise((resolve, reject) => {
    if (pending) return reject(new Error('result wait already pending'));
    const timer = setTimeout(() => { pending = null; reject(new Error('POST-back timed out')); }, timeout);
    pending = { resolve: (value) => { clearTimeout(timer); pending = null; resolve(value); },
      reject: (error) => { clearTimeout(timer); pending = null; reject(error); } };
  });
  const server = createServer(async (req, res) => {
    const path = decodeURIComponent(new URL(req.url, 'http://x').pathname);
    if (path === '/__tda_result' && req.method === 'POST') {
      if (!pending) { res.writeHead(409); res.end(); return; }
      try {
        const chunks = [];
        let size = 0;
        for await (const chunk of req) {
          size += chunk.length;
          if (size > 16 * 1024 * 1024) throw new Error('result too large');
          chunks.push(chunk);
        }
        const value = JSON.parse(Buffer.concat(chunks).toString('utf8'));
        pending?.resolve(value);
        res.writeHead(204); res.end();
      } catch { res.writeHead(400); res.end(); }
      return;
    }
    const entry = { path, status: 404, type: null, sha256: null, bytes: 0 };
    try {
      let file = normalize(join(root, path));
      if (file !== root && !file.startsWith(root + sep)) throw new Error('outside root');
      if ((await stat(file)).isDirectory()) file = join(file, 'index.html');
      const body = await readFile(file);
      const ext = extname(file);
      entry.type = ext === '.wasm' ? wasmType : (TYPES[ext] ?? 'application/octet-stream');
      entry.status = 200;
      entry.bytes = body.length;
      if (ext === '.wasm') entry.sha256 = createHash('sha256').update(body).digest('hex');
      res.writeHead(200, { 'Content-Type': entry.type, 'Content-Length': body.length, 'Cache-Control': 'no-store' });
      res.end(req.method === 'HEAD' ? undefined : body);
    } catch {
      res.writeHead(404, { 'Content-Type': 'text/plain' });
      res.end('not found');
    }
    log.push(entry);
  });
  await new Promise((resolve, reject) => { server.once('error', reject); server.listen(0, '127.0.0.1', resolve); });
  const { port } = server.address();
  return {
    url: `http://127.0.0.1:${port}`,
    log,
    waitForResult,
    close: () => new Promise((resolve) => { pending?.reject(new Error('server closed')); server.closeAllConnections(); server.close(resolve); })
  };
}
