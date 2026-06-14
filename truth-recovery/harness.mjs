// harness.mjs — shim that delegates to the Python harness.
//
// metaforge's engine is PURE PYTHON (metaforge/common.py), so the real
// known-truth benchmark lives in harness.py and runs the engine's own
// pooling functions directly. This .mjs exists only because the sweep
// recipe names harness.mjs; it shells out to the Python harness so a
// `node truth-recovery/harness.mjs` invocation still works.
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { dirname, join } from "node:path";

const here = dirname(fileURLToPath(import.meta.url));
const py = process.platform === "win32" ? "python" : "python3";
try {
  const out = execFileSync(py, [join(here, "harness.py"), ...process.argv.slice(2)], {
    encoding: "utf8",
  });
  process.stdout.write(out);
} catch (e) {
  process.stdout.write(String(e.stdout || ""));
  process.stderr.write(String(e.stderr || e.message));
  process.exit(1);
}
