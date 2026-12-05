import assert from "node:assert/strict";
import { fileURLToPath } from "node:url";
import { build } from "esbuild";

const built = await build({
  entryPoints: [fileURLToPath(new URL("../src/posterior.ts", import.meta.url))],
  bundle: true, platform: "node", format: "esm", write: false,
});
const source = Buffer.from(built.outputFiles[0].contents).toString("base64");
const { PosteriorSummary } = await import(`data:text/javascript;base64,${source}`);
const majority = { newick: "((a:1,b:1):1,(c:1,d:1):1);", root_age: 2 };
const first = { newick: "((a:1,c:1):1,(b:1,d:1):1);", root_age: 2 };
const summary = new PosteriorSummary({ tip_labels: ["a", "b", "c", "d"], chains: [[first, majority, majority]] });
assert.equal(summary.maxCredibilityTree(), summary.trees[1]);
assert.equal(summary.supportForTaxa(new Set([0, 1])), 2 / 3);
console.log("Maximum clade credibility chooses the supported draw.");


const datedDraw = (age) => ({ newick: "(a:10,b:10);", root_age: age });
const dated = new PosteriorSummary({
  tip_labels: ["a", "b"],
  chains: [[datedDraw(400), datedDraw(100)], [datedDraw(300), datedDraw(200)]],
});
// NumPy's default linear quantiles use the fractional index p * (n - 1).
const root = dated.scalarSummary("root_age");
for (const [actual, expected] of [[root.q05, 115], [root.q50, 250], [root.q95, 385]]) {
  assert(Math.abs(actual - expected) < 1e-10);
}
const one = new PosteriorSummary({ tip_labels: ["a", "b"], chains: [[datedDraw(400)]] });
const single = one.scalarSummary("root_age");
assert.deepEqual([single.q05, single.q50, single.q95], [400, 400, 400]);
console.log("Root intervals use interpolated quantiles across displayed chains.");
