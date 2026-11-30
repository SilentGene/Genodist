// SPDX-License-Identifier: AGPL-3.0-or-later
// A pool of biowasm (Aioli) WebWorkers. Each worker has its own virtual file system; files and
// databases a task needs are written to a worker once and reused by later tasks on that worker.

// makeblastdb is the base module (it owns the shared file system and is needed by ANI and BLAST).
// With Aioli's separate "base/1.0.0" module, the other tools ran without doing anything.
const TOOLS = [
  { tool: "blast", program: "makeblastdb", version: "2.17.0" },
  { tool: "blast", program: "blastn", version: "2.17.0", loading: "lazy" },
  { tool: "blast", program: "blastp", version: "2.17.0", loading: "lazy" },
  { tool: "diamond", version: "2.2.8", loading: "lazy" },
];
const DIR = "/shared/data";
const enc = new TextEncoder();

export class ToolPool {
  constructor(size) {
    this.size = size;
    this.workers = [];
    this.queue = [];
  }

  async init() {
    this.workers = await Promise.all(
      Array.from({ length: this.size }, async () => ({
        cli: await new Aioli(TOOLS.map((t) => ({ ...t })), { printInterleaved: false }),
        have: new Set(), // files present in this worker
        busy: false,
      })),
    );
  }

  _acquire() {
    const free = this.workers.find((w) => !w.busy);
    if (free) {
      free.busy = true;
      return Promise.resolve(free);
    }
    return new Promise((resolve) => this.queue.push(resolve));
  }

  _release(w) {
    const next = this.queue.shift();
    if (next) next(w);
    else w.busy = false;
  }

  /**
   * task = { files: {name: text}, steps: [{program, args, creates: [names]}], read: [names] }
   * Steps whose `creates` files already exist in the worker are skipped (e.g. cached databases).
   * Returns {name: text} for the files listed in `read`.
   */
  async run(task) {
    const w = await this._acquire();
    try {
      for (const [name, text] of Object.entries(task.files || {})) {
        if (w.have.has(name)) continue;
        await w.cli.write({ path: `${DIR}/${name}`, buffer: enc.encode(text) });
        w.have.add(name);
      }
      for (const step of task.steps) {
        if (step.creates?.length && step.creates.every((f) => w.have.has(f))) continue;
        const out = await w.cli.exec(step.program, step.args);
        const present = new Set(await w.cli.ls(DIR));
        const missing = (step.creates || []).filter((f) => !present.has(f));
        if (missing.length) throw new Error(`${step.program} did not create ${missing.join(", ")}: ${out.stderr || out.stdout}`);
        (step.creates || []).forEach((f) => w.have.add(f));
      }
      const result = {};
      for (const name of task.read || []) result[name] = await w.cli.cat(`${DIR}/${name}`);
      return result;
    } finally {
      this._release(w);
    }
  }
}
