// SPDX-License-Identifier: AGPL-3.0-or-later
// Pyodide in a WebWorker: loads the GenoDist Python modules (copied from genodist/core by
// build_core.py) and answers {id, fn, args} calls with webapi.<fn>(*args).
importScripts("https://cdn.jsdelivr.net/pyodide/v0.29.3/full/pyodide.js");

let ready = (async () => {
  const py = await loadPyodide();
  await py.loadPackage(["numpy", "scipy", "pyrodigal"]);
  const base = new URL("../py/", self.location.href);
  const files = await (await fetch(new URL("manifest.json", base))).json();
  for (const f of files) {
    const text = await (await fetch(new URL(f, base))).text();
    const path = `/home/pyodide/${f}`;
    py.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
    py.FS.writeFile(path, text);
  }
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide'); import webapi");
  return { py, api: py.pyimport("webapi") };
})();

onmessage = async (e) => {
  const { id, fn, args } = e.data;
  try {
    const { api } = await ready;
    if (fn === "__ready__") return postMessage({ id, result: true });
    const result = api[fn](...args);
    postMessage({ id, result: typeof result?.toJs === "function" ? result.toJs() : result });
  } catch (err) {
    postMessage({ id, error: String(err.message || err) });
  }
};
