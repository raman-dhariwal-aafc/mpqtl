/* Module Web Worker (started with {type: "module"}; Pyodide 314 refuses classic workers): loads Pyodide + namagic once, then executes calls from the page. Everything stays in the browser.
   Locations come from config.json (self-hosted Pyodide in ./pyodide/ by default) and wheels/manifest.json. */
let py = null;
function post(type, extra) { self.postMessage(Object.assign({ type }, extra || {})); }
const absolute = (u) => (typeof self.location !== "undefined" && self.location.href) ? new URL(u, self.location.href).href : u;

async function init(override) {
  const cfg = await (await fetch("config.json")).json();
  let base = override || cfg.pyodide;
  if (!/^https?:/.test(base)) base = absolute(base);
  if (!base.endsWith("/")) base += "/";
  post("status", { text: "Downloading Python (Pyodide)…" });
  const mod = await import(base + "pyodide.mjs");
  py = await mod.loadPyodide({ indexURL: base });
  py.setStdout({ batched: (m) => post("log", { text: m }) });
  py.setStderr({ batched: (m) => post("log", { text: m }) });
  post("status", { text: "Loading numpy, scipy, pandas, scikit-learn…" });
  await py.loadPackage(["numpy", "scipy", "pandas", "scikit-learn", "micropip", "narwhals", "packaging"]);
  post("status", { text: "Installing namagic…" });
  const manifest = await (await fetch(cfg.wheelsManifest)).json();
  const dir = cfg.wheelsManifest.replace(/[^/]*$/, "");
  for (const w of manifest.wheels) {
    const r = await fetch(dir + w);
    if (!r.ok) throw new Error("Cannot fetch " + dir + w + " (" + r.status + ")");
    py.FS.writeFile("/tmp/" + w, new Uint8Array(await r.arrayBuffer()));
  }
  await py.runPythonAsync("import micropip\n" + manifest.wheels.map((w) => `await micropip.install("emfs:/tmp/${w}", deps=False)`).join("\n"));
  py.runPython(await (await fetch("app.py")).text());
  post("status", { text: "Ready", ready: true });
}

function writeFiles(files) {
  try { py.FS.mkdirTree("/data"); } catch (e) {}
  for (const f of py.FS.readdir("/data")) if (f !== "." && f !== "..") py.FS.unlink("/data/" + f);
  for (const [name, buf] of Object.entries(files || {})) py.FS.writeFile("/data/" + name, new Uint8Array(buf));
}

self.onmessage = async (e) => {
  const m = e.data;
  try {
    if (m.type === "init") { await init(m.pyodideBase); return; }
    if (m.type === "call") {
      if (!py) throw new Error("Python is still loading");
      if (m.files && Object.keys(m.files).length) writeFiles(m.files);
      post("result", { id: m.id, data: JSON.parse(py.globals.get(m.fn)(JSON.stringify(m.args || {}))) });
    }
  } catch (err) {
    post("error", { id: m.id, text: String(err && err.message ? err.message : err).split("\n").filter(Boolean).slice(-6).join("\n") });
  }
};
