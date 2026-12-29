#!/usr/bin/env node
"use strict";

const fs = require("fs");
const path = require("path");
const os = require("os");

const MAX_INPUT_BYTES = 16 * 1024 * 1024; // 16 MiB fail-closed cap
const SCHEMA_VERSION = "pysal-cli/1.0";
const VERSION = "0.2.1";

const SUBCOMMANDS = new Set([
  "weights",
  "moran",
  "moran-bv",
  "lisa",
  "geary",
  "hotspot",
  "ripley",
  "sar",
  "sem",
  "sdm",
  "gwr",
  "audit",
  "diff",
  "export-geojson",
  "render-svg",
  "render-html",
]);

function printHelp() {
  const txt = [
    `moonbit-pysal CLI v${VERSION} (${SCHEMA_VERSION})`,
    "Pure MoonBit spatial statistics, ESDA, point patterns, and spatial econometrics.",
    "",
    "Usage:",
    "  node tools/pysal.cjs <subcommand> [input_file] [options]",
    "  node tools/pysal.cjs diff <file_a> <file_b> [options]",
    "",
    "Subcommands:",
    "  weights         Build spatial weights (knn, queen, rook, distance, kernel) / export .gal|.gwt",
    "  moran           Global Moran's I (Normal, Randomization, SplitMix64 permutation)",
    "  moran-bv        Bivariate Global Moran's I (x_i vs spatial lag of y)",
    "  lisa            Local Moran's I_i (LISA) with HH/LL/HL/LH cluster classification",
    "  geary           Global Geary's C spatial autocorrelation",
    "  hotspot         Getis-Ord General G and Local Gi / Gi* hotspot/coldspot analysis",
    "  ripley          2D Ripley's K(r), Besag L(r)-r, G-function, and Clark-Evans index R",
    "  sar             OLS + LM/RLM diagnostics + Exact Score-Refined ML SAR + spillover impacts",
    "  sem             OLS + Exact Score-Refined ML Spatial Error Model (SEM)",
    "  sdm             OLS + Exact Score-Refined ML Spatial Durbin Model (SDM) + impacts",
    "  gwr             Geographically Weighted Regression with golden-section AICc bandwidth",
    "  audit           Run independent ESDA + SPREG (+ optional --with-gwr) certificates (exit 3 on fail)",
    "  diff            Compare two spatial datasets (e.g. m/km/ft unit twin; exit 3 on drift > tol)",
    "  export-geojson  Export RFC 7946 GeoJSON FeatureCollection enriched with LISA & Gi* results",
    "  render-svg      Render offline 3-panel SVG (Moran scatterplot + LISA map + distribution)",
    "  render-html     Render offline HTML5 spatial analytics & econometrics dashboard",
    "",
    "Common Options:",
    "  --stdin                  Read raw bytes from stdin (max 16 MiB; UTF-8/UTF-16 LE/BE BOM)",
    "  --out <path>             Write output atomically to file",
    "  --exclusive              Fail with exit code 2 if --out target already exists",
    "  --y <col>                Dependent / target numeric column name",
    "  --x <c1,c2,...>          Comma-separated covariate column names",
    "  --weights <type>         knn | queen | rook | distance | kernel (default: knn)",
    "  --k <int>                Neighbor count for knn / adaptive kernel (default: 4)",
    "  --threshold <meters>     Distance-band threshold in meters (default: 2500)",
    "  --transform <R|B|V|S>    Weight standardization (default: R)",
    "  --kernel <name>          gaussian | bisquare",
    "  --mode <adaptive|fixed>  GWR kernel mode (default: adaptive)",
    "  --bandwidth <num>        Explicit GWR bandwidth (omit for AICc golden-section search)",
    "  --permutations <int>     Monte Carlo permutations (default: 999)",
    "  --alpha <float>          Significance level (default: 0.05)",
    "  --seed <int>             Deterministic SplitMix64 PRNG seed (default: 42)",
    "  --correction <mode>      Ripley edge correction: isotropic | border | none",
    "  --radii <r1,r2,...>      Comma-separated positive radii for Ripley K/L",
    "  --kind <gistar|gi>       Local Getis-Ord variant (default: gistar)",
    "  --min-moran <float>      Audit CI gate threshold for Global Moran's I",
    "  --no-spreg               Skip SPREG checks during audit",
    "  --with-gwr               Include GWR AICc + audit_gwr checks during audit",
    "  --export-gal             Export weights in GeoDa/PySAL .gal format (weights subcommand)",
    "  --export-gwt             Export weights in GeoDa/PySAL .gwt format (weights subcommand)",
    "  --tol <float>            Drift tolerance for diff subcommand (default: 1e-9)",
    "  --title <string>         Report title for render-svg / render-html",
    "  --help | -h              Show help",
    "  --version | -v           Show version",
    "",
    "Exit Codes:",
    "  0  Success / audit certified / diff within tolerance",
    "  2  Input, IO, encoding, 16 MiB cap, schema, or --exclusive collision error",
    "  3  Audit certificate failure or diff drift exceeding --tol",
  ].join("\n");
  process.stdout.write(txt + "\n");
}

function makeErrorJson(cmd, msg) {
  return JSON.stringify({
    schema_version: SCHEMA_VERSION,
    command: cmd || "cli",
    exit_code: 2,
    ok: false,
    error: msg,
  });
}

function loadMoonBitBundle() {
  const repoRoot = path.resolve(__dirname, "..");
  const candidates = [
    path.join(repoRoot, "_build", "js", "release", "build", "js", "js.js"),
    path.join(repoRoot, "_build", "js", "debug", "build", "js", "js.js"),
    path.join(repoRoot, "target", "js", "release", "build", "js", "js.js"),
    path.join(repoRoot, "target", "js", "debug", "build", "js", "js.js"),
  ];
  for (const cand of candidates) {
    if (fs.existsSync(cand)) {
      return require(cand);
    }
  }
  throw new Error(
    "Compiled MoonBit JS bundle not found. Run `moon build --target js --release --deny-warn` first."
  );
}

function readFileCapped(filePath) {
  let stat;
  try {
    stat = fs.statSync(filePath);
  } catch (err) {
    throw new Error(`cannot read input file '${filePath}': ${err.message}`);
  }
  if (!stat.isFile()) {
    throw new Error(`input path is not a regular file: '${filePath}'`);
  }
  if (stat.size > MAX_INPUT_BYTES) {
    throw new Error(
      `input file '${filePath}' is ${stat.size} bytes, exceeding 16 MiB cap (${MAX_INPUT_BYTES} bytes)`
    );
  }
  const buf = fs.readFileSync(filePath);
  return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
}

function readStdinCapped() {
  return new Promise((resolve, reject) => {
    const chunks = [];
    let total = 0;
    let settled = false;
    process.stdin.on("data", (chunk) => {
      if (settled) return;
      total += chunk.length;
      if (total > MAX_INPUT_BYTES) {
        settled = true;
        process.stdin.destroy();
        reject(
          new Error(
            `stdin input exceeded 16 MiB cap (${MAX_INPUT_BYTES} bytes)`
          )
        );
        return;
      }
      chunks.push(chunk);
    });
    process.stdin.on("error", (err) => {
      if (!settled) {
        settled = true;
        reject(new Error(`stdin read error: ${err.message}`));
      }
    });
    process.stdin.on("end", () => {
      if (!settled) {
        settled = true;
        const buf = Buffer.concat(chunks, total);
        resolve(new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength));
      }
    });
  });
}

function writeOutputAtomic(outPath, content, exclusive) {
  const absOut = path.resolve(outPath);
  const dir = path.dirname(absOut);
  if (!fs.existsSync(dir)) {
    fs.mkdirSync(dir, { recursive: true });
  }
  if (exclusive) {
    // Direct O_CREAT | O_EXCL atomic creation: never overwrites existing file
    let fd;
    try {
      fd = fs.openSync(absOut, "wx");
    } catch (err) {
      if (err && err.code === "EEXIST") {
        throw new Error(
          `output file already exists with --exclusive: '${outPath}'`
        );
      }
      throw new Error(`cannot open output file '${outPath}': ${err.message}`);
    }
    try {
      fs.writeFileSync(fd, content, "utf8");
    } finally {
      fs.closeSync(fd);
    }
    return;
  }
  // Atomic write via sibling temp file + rename
  const tmpName = `.pysal-tmp-${process.pid}-${Date.now()}-${Math.random()
    .toString(16)
    .slice(2)}`;
  const tmpPath = path.join(dir, tmpName);
  try {
    fs.writeFileSync(tmpPath, content, { encoding: "utf8", flag: "wx" });
    fs.renameSync(tmpPath, absOut);
  } catch (err) {
    try {
      if (fs.existsSync(tmpPath)) fs.unlinkSync(tmpPath);
    } catch (_cleanupErr) {
      // ignore cleanup errors after failure
    }
    throw new Error(`failed writing output '${outPath}': ${err.message}`);
  }
}

function parseNumberStrict(raw, flagName) {
  const n = Number(raw);
  if (!Number.isFinite(n)) {
    throw new Error(`invalid numeric value for ${flagName}: '${raw}'`);
  }
  return n;
}

function parseArgs(argv) {
  if (argv.length === 0) {
    return { help: true };
  }
  if (argv.includes("--help") || argv.includes("-h")) {
    return { help: true };
  }
  if (argv.includes("--version") || argv.includes("-v")) {
    return { version: true };
  }
  const cmd = argv[0];
  if (!SUBCOMMANDS.has(cmd)) {
    throw new Error(
      `unknown subcommand '${cmd}'. Run with --help to view supported subcommands.`
    );
  }
  const positionals = [];
  const opts = {};
  let useStdin = false;
  let outPath = null;
  let exclusive = false;

  const valueFlags = new Set([
    "--out",
    "--y",
    "--x",
    "--weights",
    "--k",
    "--threshold",
    "--alpha",
    "--transform",
    "--kernel",
    "--mode",
    "--bandwidth",
    "--permutations",
    "--simulations",
    "--seed",
    "--correction",
    "--radii",
    "--kind",
    "--min-moran",
    "--tol",
    "--title",
  ]);

  for (let i = 1; i < argv.length; i++) {
    const arg = argv[i];
    if (arg === "--stdin") {
      useStdin = true;
    } else if (arg === "--exclusive") {
      exclusive = true;
    } else if (arg === "--no-spreg") {
      opts.with_spreg = false;
    } else if (arg === "--with-gwr") {
      opts.with_gwr = true;
    } else if (arg === "--export-gal") {
      opts.export_format = "gal";
    } else if (arg === "--export-gwt") {
      opts.export_format = "gwt";
    } else if (arg === "--inverse-distance") {
      opts.binary = false;
    } else if (valueFlags.has(arg)) {
      if (i + 1 >= argv.length) {
        throw new Error(`missing value after option ${arg}`);
      }
      const val = argv[++i];
      switch (arg) {
        case "--out":
          outPath = val;
          break;
        case "--y":
          opts.y = val;
          break;
        case "--x":
          opts.x = val
            .split(",")
            .map((s) => s.trim())
            .filter((s) => s.length > 0);
          break;
        case "--weights":
          opts.weights = val;
          break;
        case "--k":
          opts.k = Math.trunc(parseNumberStrict(val, "--k"));
          break;
        case "--threshold":
          opts.threshold = parseNumberStrict(val, "--threshold");
          break;
        case "--alpha":
          opts.alpha = parseNumberStrict(val, "--alpha");
          break;
        case "--transform":
          opts.transform = val;
          break;
        case "--kernel":
          opts.kernel = val;
          break;
        case "--mode":
          opts.mode = val;
          break;
        case "--bandwidth":
          opts.bandwidth = parseNumberStrict(val, "--bandwidth");
          break;
        case "--permutations":
          opts.permutations = Math.trunc(parseNumberStrict(val, "--permutations"));
          break;
        case "--simulations":
          opts.simulations = Math.trunc(parseNumberStrict(val, "--simulations"));
          break;
        case "--seed":
          opts.seed = Math.trunc(parseNumberStrict(val, "--seed"));
          break;
        case "--correction":
          opts.correction = val;
          break;
        case "--radii":
          opts.radii = val
            .split(",")
            .map((s) => parseNumberStrict(s.trim(), "--radii"));
          break;
        case "--kind":
          opts.kind = val;
          break;
        case "--min-moran":
          opts.min_moran = parseNumberStrict(val, "--min-moran");
          break;
        case "--tol":
          opts.tol = parseNumberStrict(val, "--tol");
          break;
        case "--title":
          opts.title = val;
          break;
      }
    } else if (arg.startsWith("-")) {
      throw new Error(`unknown CLI flag '${arg}'`);
    } else {
      positionals.push(arg);
    }
  }

  if (exclusive && !outPath) {
    throw new Error("--exclusive requires --out <path>");
  }

  return {
    cmd,
    positionals,
    opts,
    useStdin,
    outPath,
    exclusive,
  };
}

async function main() {
  let parsed;
  try {
    parsed = parseArgs(process.argv.slice(2));
  } catch (err) {
    process.stderr.write(makeErrorJson(process.argv[2], err.message) + "\n");
    process.exit(2);
  }

  if (parsed.help) {
    printHelp();
    process.exit(0);
  }
  if (parsed.version) {
    process.stdout.write(`moonbit-pysal ${VERSION} (${SCHEMA_VERSION})\n`);
    process.exit(0);
  }

  const { cmd, positionals, opts, useStdin, outPath, exclusive } = parsed;

  let bundle;
  try {
    bundle = loadMoonBitBundle();
  } catch (err) {
    process.stderr.write(makeErrorJson(cmd, err.message) + "\n");
    process.exit(2);
  }

  let rawResponse;
  try {
    if (cmd === "diff") {
      if (positionals.length !== 2) {
        throw new Error("diff requires exactly two input files: diff <file_a> <file_b>");
      }
      const bytesA = readFileCapped(positionals[0]);
      const bytesB = readFileCapped(positionals[1]);
      rawResponse = bundle.cli_diff(bytesA, bytesB, JSON.stringify(opts));
    } else {
      let bytes;
      if (useStdin) {
        if (positionals.length > 0) {
          throw new Error("cannot specify both an input file and --stdin");
        }
        bytes = await readStdinCapped();
      } else {
        if (positionals.length !== 1) {
          throw new Error(`subcommand '${cmd}' requires one input file or --stdin`);
        }
        bytes = readFileCapped(positionals[0]);
      }
      const optsJson = JSON.stringify(opts);
      const dispatch = {
        weights: bundle.cli_weights,
        moran: bundle.cli_moran,
        "moran-bv": bundle.cli_moran_bv,
        lisa: bundle.cli_lisa,
        geary: bundle.cli_geary,
        hotspot: bundle.cli_hotspot,
        ripley: bundle.cli_ripley,
        sar: bundle.cli_sar,
        sem: bundle.cli_sem,
        sdm: bundle.cli_sdm,
        gwr: bundle.cli_gwr,
        audit: bundle.cli_audit,
        "export-geojson": bundle.cli_export_geojson,
        "render-svg": bundle.cli_render_svg,
        "render-html": bundle.cli_render_html,
      };
      const fn = dispatch[cmd];
      rawResponse = fn(bytes, optsJson);
    }
  } catch (err) {
    process.stderr.write(makeErrorJson(cmd, err.message) + "\n");
    process.exit(2);
  }

  let envelope;
  try {
    envelope = JSON.parse(rawResponse);
  } catch (err) {
    process.stderr.write(
      makeErrorJson(cmd, `malformed MoonBit JSON response: ${err.message}`) + "\n"
    );
    process.exit(2);
  }

  const exitCode = typeof envelope.exit_code === "number" ? envelope.exit_code : 2;
  const isArtifact =
    (cmd === "render-svg" ||
      cmd === "render-html" ||
      cmd === "export-geojson" ||
      (cmd === "weights" && Boolean(opts.export_format))) &&
    exitCode === 0 &&
    typeof envelope.artifact === "string";
  const outputText = isArtifact ? envelope.artifact : JSON.stringify(envelope, null, 2) + "\n";

  if (exitCode === 2) {
    process.stderr.write(outputText);
    process.exit(2);
  }

  if (outPath) {
    try {
      writeOutputAtomic(outPath, outputText, exclusive);
    } catch (err) {
      process.stderr.write(makeErrorJson(cmd, err.message) + "\n");
      process.exit(2);
    }
  } else {
    process.stdout.write(outputText);
  }
  process.exit(exitCode);
}

main();
