import { execFileSync, spawn } from 'node:child_process';
import { createHash, randomUUID } from 'node:crypto';
import { once } from 'node:events';
import { copyFile, cp, mkdir, mkdtemp, readFile, realpath, rm, writeFile } from 'node:fs/promises';
import { createServer } from 'node:http';
import type { AddressInfo } from 'node:net';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { parse, stringify } from 'yaml';
import { test as base, expect } from '@playwright/test';

export const sha = (bytes: string | Buffer) => createHash('sha256').update(bytes).digest('hex');
export const rows = Array.from({ length: 96 }, (_, index) => {
  const sample = 'S' + String(index + 1).padStart(3, '0');
  return { row_id: 'row-' + sample, cells: { sample, fragments: String(index + 1) } };
});
const original = resolve('../packs/sample-count');

type PackSet = 'default' | 'signals' | 'pair' | 'references' | 'catalog' | 'native' | 'reverse';

const reportPack = resolve('../packs/hitrac-preprocess');

// Reuse the Pack's synthetic emitter. Only its temporary copy can execute.
async function reportSite(root: string, binary: string, pack: string, mode: 'native' | 'reverse', reference: string) {
  execFileSync('python3', ['-B', '-c', `
from probe_qc import PACK, build, host
from pathlib import Path
import sys
build(Path(sys.argv[2]), host(sys.argv[1], 'compile', PACK), sys.argv[3])
`, binary, pack, mode], { cwd: join(reportPack, 'fixtures') });
  execFileSync(binary, ['pack', 'compile', pack, '--write', '--json']);
  const fixtures = join(pack, 'fixtures');
  const [fixture] = JSON.parse(await readFile(join(fixtures, 'conformance.json'), 'utf8'));
  await cp(join(fixtures, 'reference'), join(reference, 'reference'), { recursive: true });
  const intake = join(root, 'intake');
  await mkdir(intake);
  for (const sample of fixture.inputs.samples) {
    for (const n of [1, 2]) {
      await copyFile(join(fixtures, sample['fastq_' + n]), join(intake, sample.sample_id + '_R' + n + '.fastq.gz'));
    }
  }
  return {
    Reference: fixture.reference, PlanFiles: fixture.plan_files, ScanRoots: { intake },
    ReadOnlyPacks: [{ PackDir: reportPack, PackLockSHA256: sha(await readFile(join(reportPack, 'pack.lock.json'))) }],
  };
}

async function browserPack(root: string, binary: string, id: string, set: PackSet, name?: string) {
  const dir = join(root, id);
  for (const sub of ['upstream', 'hooks']) await mkdir(join(dir, sub), { recursive: true });
  for (const file of ['upstream/params.json', 'upstream/sample.json', 'dictionary.json']) {
    await copyFile(join(original, file), join(dir, file));
  }
  const decl = parse(await readFile(join(original, 'workflow.yaml'), 'utf8'));
  decl.id = id;
  if (set === 'pair' && id === 'second-count') decl.version = '2.0.0';
  if (name) decl.name = name;
  if (set === 'references') {
    const path = join(dir, 'upstream/params.json');
    const params = JSON.parse(await readFile(path, 'utf8'));
    params.properties.resource = { type: 'string', format: 'file-path' };
    await writeFile(path, JSON.stringify(params));
    decl.reference = { contract: 'counter', bind_params: { table: 'resource' } };
    decl.engine.samplesheet.internal_columns = ['reference_id'];
  }
  if (set === 'signals') {
    decl.qualification_tier = 'standard';
    delete decl.hooks;
    decl.engine.output_mode = 'files';
    decl.outputs.required_anchors = [];
    decl.outputs.artifacts.push({
      role: 'signal', glob: '{sample}/coverage.bw', scope: 'sample', cardinality: 'one', format_profile: 'binary',
    });
    decl.tracks = [{ source_role: 'signal', content_format: 'bigwig', converter_id: 'native' }];
    decl.handoffs = [{ profile: 'delivery', required: true, include_roles: ['signal', 'counts'] }];
    const dictionary = JSON.parse(await readFile(join(dir, 'dictionary.json'), 'utf8'));
    dictionary.formats.binary = {
      media_type: 'application/octet-stream', encoding: 'identity', reader: 'bytes', visibility: 'public',
      entity_level: 'file', unit: 'bytes', scaling: 'none', columns: [],
    };
    await writeFile(join(dir, 'dictionary.json'), JSON.stringify(dictionary));
    await copyFile(resolve('e2e-go/fixture/signals.py'), join(dir, decl.engine.entrypoint));
  } else {
    decl.engine.entrypoint = 'upstream/count.sh';
    await copyFile(resolve('e2e-go/fixture/count.sh'), join(dir, decl.engine.entrypoint));
    await copyFile(resolve('e2e-go/fixture/oneshot.sh'), join(dir, 'hooks/oneshot.sh'));
    decl.hooks = Object.fromEntries(['extract', 'qc'].map(verb => [verb, { interpreter: 'sh', entry: 'hooks/oneshot.sh' }]));
  }
  decl.upstream.revision = sha(await readFile(join(dir, decl.engine.entrypoint)));
  await writeFile(join(dir, 'workflow.yaml'), stringify(decl));
  execFileSync(binary, ['pack', 'compile', dir, '--write', '--json']);
  return dir;
}

// The sidecar implements only the AG-UI plugin protocol. The browser submits
// every application request to the Go server and authenticates there.
function suggestionSlot() {
  const calls: { cookie: boolean; authorization: boolean }[] = [];
  const proposal: { commands?: object[]; proposal_id?: string; agent_id?: string } = {};
  const server = createServer(async (req, res) => {
    try {
      if (req.method !== 'POST' || req.url !== '/suggest') { res.writeHead(404).end(); return; }
      calls.push({ cookie: 'cookie' in req.headers, authorization: 'authorization' in req.headers });
      const chunks: Buffer[] = [];
      for await (const chunk of req) chunks.push(chunk);
      const input = JSON.parse(Buffer.concat(chunks).toString());
      const draft = JSON.parse(input.context.find((c: { description: string }) => c.description === 'draft').value);
      const patch = {
        schema_version: 'intake-patch-v1', proposal_id: proposal.proposal_id ?? randomUUID(), agent_id: proposal.agent_id ?? 'count-assistant',
        draft_id: draft.draft_id, base_revision: draft.revision, contract_sha256: draft.contract_sha256,
        commands: proposal.commands ?? draft.selected_row_ids.slice(0, 2).map((id: string, index: number) =>
          ({ type: 'set_cell', row_id: id, column: 'sample', value: 'Revised' + index })),
      };
      res.writeHead(200, { 'Content-Type': 'text/event-stream' });
      for (const frame of [
        { type: 'RUN_STARTED', threadId: input.threadId, runId: input.runId },
        { type: 'CUSTOM', name: 'helixweave.intake_patch', value: patch },
        { type: 'RUN_FINISHED', threadId: input.threadId, runId: input.runId },
      ]) res.write('data: ' + JSON.stringify(frame) + '\n\n');
      res.end();
    } catch { res.writeHead(400).end(); }
  });
  return { server, calls, proposal };
}

async function counterReferences(root: string) {
  const references = [];
  for (let i = 1; i <= 101; i++) {
    const version = 'rev-' + String(i).padStart(3, '0');
    await writeFile(join(root, version), version);
    // Canonical key order for the reference declaration's SHA-256.
    const members = [{ relative_path: version, sha256: sha(version), size_bytes: version.length, slot: 'table' }];
    references.push({ Name: 'counter-data', Version: version, Assembly: 'test', Contract: 'counter',
      Members: members, closure_sha256: sha(JSON.stringify(members)) });
  }
  return references;
}

export interface Site {
  binary: string; origin: string; workflow: string; password: string; bundleRoot: string; token: string;
  calls: ReturnType<typeof suggestionSlot>['calls'];
  proposal: ReturnType<typeof suggestionSlot>['proposal'];
}

export const test = base.extend<{ site: Site; packSet: PackSet; tokenScopes: 'read' | 'read,draft' | 'read,draft,execute' }>({
  packSet: ['default', { option: true }],
  tokenScopes: ['read', { option: true }],
  site: async ({ packSet, tokenScopes }, use) => {
    const signals = packSet === 'signals';
    const report = packSet === 'native' || packSet === 'reverse';
    const catalog = packSet === 'catalog';
    const pair = packSet === 'pair' || packSet === 'references' || catalog;
    if (!process.env.HELIXWEAVE_BINARY) throw new Error('Set HELIXWEAVE_BINARY to the Go executable with the embedded workbench');
    const binary = await realpath(process.env.HELIXWEAVE_BINARY);
    const root = await mkdtemp(join(tmpdir(), 'hw-browser-'));
    const slot = suggestionSlot();
    const reservation = createServer();
    try {
      slot.server.listen(0, '127.0.0.1');
      await once(slot.server, 'listening');
      const slotPort = (slot.server.address() as AddressInfo).port;
      reservation.listen(0, '127.0.0.1');
      await once(reservation, 'listening');
      const listen = '127.0.0.1:' + (reservation.address() as AddressInfo).port;
      const origin = 'http://' + listen;
      const image = pair || report ? undefined : process.env.HELIXWEAVE_TEST_DOCKER_IMAGE;
      const pack = report ? join(root, 'report') : image && !signals ? original : await browserPack(root, binary, 'browser-count', packSet, catalog ? 'Quick count' : undefined);
      const python = Boolean(image) || signals || report;
      const interpreter = await realpath(python ? '/usr/bin/python3' : '/usr/bin/dash');
      const volumes: Record<string, string> = {};
      for (const role of ['db_root', 'work_root', 'bundle_root', 'reference_root']) {
        volumes[role] = join(root, role);
        await mkdir(volumes[role], { mode: 0o700 });
      }
      const hooks = { Processes: { AllowSubreaper: true }, Interpreters: {
        [python ? 'python' : 'sh']: { Path: interpreter, SHA256: sha(await readFile(interpreter)) },
      } };
      const binding = async (dir: string, name: string) => {
        const profile = join(root, name + '.json');
        await writeFile(profile, JSON.stringify({
          Runtime: image ? 'docker' : 'local', Program: image ? '/usr/local/bin/python3' : interpreter,
          Image: image, Entry: join(dir, report ? 'emit.py' : python ? 'upstream/count.py' : 'upstream/count.sh'),
          Endpoint: 'browser', Profile: sha(name), Engine: 'custom', Version: '1', Config: { AllowSubreaper: true },
          TableValidator: signals || report ? { ID: 'helixweave-tables', Version: '1', SHA256: sha(await readFile(binary)) } : undefined,
        }));
        return { SiteProfile: profile, PackDir: dir, PackLockSHA256: sha(await readFile(join(dir, 'pack.lock.json'))), Hooks: hooks };
      };
      const references = packSet === 'references' ? await counterReferences(volumes.reference_root) : undefined;
      const config = join(root, 'deployment.json');
      const reportConfig = report ? await reportSite(root, binary, pack, packSet, volumes.reference_root) : {};
      await writeFile(config, JSON.stringify({
        Volumes: volumes, TemporaryCI: true, Listen: listen, Origin: origin, ...await binding(pack, 'browser'),
        References: references, ReferenceRevisions: references ? [references[0].Version] : undefined,
        ReadOnlyPacks: catalog ? [{ PackDir: original, PackLockSHA256: sha(await readFile(join(original, 'pack.lock.json'))) }] : undefined,
        ...reportConfig,
        ExecutionPacks: pair ? [{
          ...await binding(await browserPack(root, binary, 'second-count', packSet, catalog ? 'Batch count' : undefined), 'second'),
          // Leave the second runtime without its required hook interpreter.
          Hooks: catalog ? undefined : hooks,
          ReferenceRevisions: references?.map(ref => ref.Version),
        }] : [],
        SlotID: 'count-assistant', SidecarURL: 'http://127.0.0.1:' + slotPort + '/suggest',
      }));
      const password = randomUUID();
      const operator = ['--config', config, '--username', 'scientist', '--json'];
      execFileSync(binary, ['auth', 'bootstrap', ...operator], { input: password });
      const { token } = JSON.parse(execFileSync(binary,
        ['auth', 'token', '--scopes', tokenScopes, ...operator], { encoding: 'utf8' }));
      // Keep the port until the fixture has finished creating its account.
      await new Promise<void>(resolve => reservation.close(() => resolve()));
      const child = spawn(binary, ['serve', '--config', config], { cwd: root, stdio: ['ignore', 'pipe', 'pipe'] });
      const exited = once(child, 'exit');
      let diagnostic = '';
      child.stdout.on('data', b => { diagnostic += b; });
      child.stderr.on('data', b => { diagnostic += b; });
      try {
        await expect.poll(async () => {
          if (child.exitCode !== null) throw new Error(diagnostic);
          // An unrelated local service can also return an anonymous 200.
          const session = await fetch(origin + '/api/v1/auth/session', {
            headers: { Authorization: 'Bearer ' + token }, redirect: 'error',
          }).catch((err) => {
            if (err.cause?.code !== 'ECONNREFUSED') throw err;
            return null;
          });
          if (!session) return false;
          if (session.status !== 200) throw new Error('Fixture session returned HTTP ' + session.status);
          if ((await session.json()).authenticated !== true) throw new Error('Fixture session did not authenticate');
          return true;
        }).toBe(true);
        const workflow = JSON.parse(await readFile(join(pack, 'pack.lock.json'), 'utf8')).id;
        await use({ binary, origin, workflow, password,
          bundleRoot: volumes.bundle_root, token, calls: slot.calls, proposal: slot.proposal });
      } finally {
        child.kill('SIGTERM');
        const force = setTimeout(() => child.kill('SIGKILL'), 5000);
        try { await exited; } finally { clearTimeout(force); }
      }
    } finally {
      if (reservation.listening) reservation.close();
      await new Promise<void>(resolve => slot.server.close(() => resolve()));
      await rm(root, { recursive: true, force: true });
    }
  },
  page: async ({ page, site }, use) => {
    const errors: string[] = [];
    page.on('console', message => { if (message.type() === 'error') errors.push(message.text()); });
    page.on('pageerror', e => errors.push(e.message));
    await page.exposeFunction('reportCSP', (directive: string) => errors.push(directive));
    await page.addInitScript(() => document.addEventListener('securitypolicyviolation', event => {
      void (window as unknown as { reportCSP: (s: string) => void }).reportCSP(event.violatedDirective);
    }));
    const response = await page.goto(site.origin + '/login');
    expect(response?.headers()['content-security-policy']?.split(';').map(s => s.trim())).toContain("script-src 'self'");
    await page.getByLabel('Username').fill('scientist');
    await page.getByLabel('Password').fill(site.password);
    const login = page.waitForResponse(site.origin + '/api/v1/auth/login');
    await page.getByRole('button', { name: 'Sign in' }).click();
    expect((await login).status(), 'Fixture browser login').toBe(200);
    await expect(page.getByTestId('pack-catalog')).toBeVisible();
    await use(page);
    expect(errors).toEqual([]);
  },
});
