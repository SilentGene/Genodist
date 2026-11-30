// SPDX-License-Identifier: AGPL-3.0-or-later
// Promise-based calls into the Pyodide worker.
export class Py {
  constructor() {
    this.worker = new Worker(new URL("./py_worker.js", import.meta.url));
    this.pending = new Map();
    this.next = 0;
    this.worker.onmessage = (e) => {
      const { id, result, error } = e.data;
      const p = this.pending.get(id);
      this.pending.delete(id);
      error ? p.reject(new Error(error)) : p.resolve(result);
    };
  }
  call(fn, ...args) {
    const id = this.next++;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.worker.postMessage({ id, fn, args });
    });
  }
  async json(fn, ...args) {
    return JSON.parse(await this.call(fn, ...args));
  }
}
