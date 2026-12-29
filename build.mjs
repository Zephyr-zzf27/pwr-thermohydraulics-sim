/**
 * Build script for `pwr-thermohydraulics-sim` GitHub Pages Web App (`docs/`).
 *
 * 1. Copies offline KaTeX (JS, CSS, fonts, auto-render) & Marked into `docs/vendor/`
 *    so math and Markdown render 100% reliably offline & on GitHub Pages with ZERO CDN risk.
 * 2. Copies generated vector SVG figures from `assets/figures/` to `docs/figures/`.
 * 3. Bundles all 8 illustrated bilingual chapters from `notes/` (EN) & `notes-zh/` (ZH)
 *    into `docs/data.js`.
 * 4. Writes `docs/.nojekyll`.
 *
 * Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
 */

import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

const ROOT = __dirname;
const DOCS_DIR = path.join(ROOT, "docs");
const NOTES_DIR = path.join(ROOT, "notes");
const NOTES_ZH_DIR = path.join(ROOT, "notes-zh");
const FIGURES_SRC = path.join(ROOT, "assets", "figures");
const FIGURES_DST = path.join(DOCS_DIR, "figures");
const VENDOR_DST = path.join(DOCS_DIR, "vendor");
const SITE_TOOLS_NM = path.resolve(
  "C:\\Users\\21562\\.gemini\\antigravity\\scratch\\site-tools\\node_modules"
);

const CHAPTER_META = [
  {
    file: "01-pwr-primary-loop-architecture.md",
    num: "01",
    enTitle: "PWR Primary Loop Architecture & Energy Balance",
    zhTitle: "压水堆一回路系统架构与能量平衡",
    enTag: "HPR1000 · Rankine Cycle",
    zhTag: "华龙一号 · 能量守恒",
    readMin: 6,
  },
  {
    file: "02-fuel-pin-heat-conduction.md",
    num: "02",
    enTitle: "Cylindrical Fuel Pin Heat Conduction & Conductivity Integral",
    zhTitle: "圆柱形燃料棒导热与热导率积分",
    enTag: "Fink UO₂ k(T) · Gap",
    zhTag: "UO₂ 导热 · 气隙传热",
    readMin: 7,
  },
  {
    file: "03-convection-and-dittus-boelter.md",
    num: "03",
    enTitle: "Subchannel Forced Convection & Dittus–Boelter",
    zhTitle: "子通道强迫对流换热与 Dittus–Boelter 关系式",
    enTag: "Re · Pr · Nu · Dh",
    zhTag: "湍流对流 · 水力直径",
    readMin: 6,
  },
  {
    file: "04-two-phase-flow-and-boiling.md",
    num: "04",
    enTitle: "Two-Phase Flow, Boiling Curve & Subcooled Boiling",
    zhTitle: "两相流动、沸腾曲线与过冷泡核沸腾",
    enTag: "Nukiyama · ONB · Thom",
    zhTag: "泡核沸腾 · Thom 关系式",
    readMin: 7,
  },
  {
    file: "05-chf-and-dnbr-safety-margin.md",
    num: "05",
    enTitle: "Critical Heat Flux (CHF), W-3 Correlation & DNBR Margin",
    zhTitle: "临界热流密度（CHF）、W-3 与 DNBR 安全裕量",
    enTag: "W-3 · Tong F-Factor",
    zhTag: "偏离泡核沸腾 · Tong F 因子",
    readMin: 8,
  },
  {
    file: "06-hot-channel-factors.md",
    num: "06",
    enTitle: "Nuclear & Engineering Hot-Channel Factors",
    zhTitle: "核热管因子与工程热管因子",
    enTag: "Fq · FΔH · Operating Map",
    zhTag: "热管因子 · 运行包线",
    readMin: 6,
  },
  {
    file: "07-lofa-and-decay-heat-transients.md",
    num: "07",
    enTitle: "LOFA Pump Coastdown, SCRAM & Decay Heat Transients",
    zhTitle: "失流事故（LOFA）、主泵惰转与停堆衰变热",
    enTag: "Flywheel · ANS-5.1 · PCT",
    zhTag: "主泵惰转 · 停堆衰变热",
    readMin: 8,
  },
  {
    file: "08-marine-and-smr-thermal-hydraulics.md",
    num: "08",
    enTitle: "Marine Nuclear Propulsion & Integral SMR Thermal-Hydraulics",
    zhTitle: "船用核动力与一体化小型堆（SMR）热工水力",
    enTag: "HEU 三海一核 · Ocean Motion",
    zhTag: "哈工程特色 · 摇摆起伏两相流",
    readMin: 7,
  },
];

function ensureDir(dir) {
  fs.mkdirSync(dir, { recursive: true });
}

function copyFileChecked(src, dst) {
  if (!fs.existsSync(src)) {
    throw new Error(`Missing required source asset: ${src}`);
  }
  ensureDir(path.dirname(dst));
  fs.copyFileSync(src, dst);
}

function copyDirFiles(srcDir, dstDir, filterFn = () => true) {
  if (!fs.existsSync(srcDir)) {
    throw new Error(`Missing source directory: ${srcDir}`);
  }
  ensureDir(dstDir);
  let count = 0;
  for (const entry of fs.readdirSync(srcDir)) {
    const s = path.join(srcDir, entry);
    const d = path.join(dstDir, entry);
    if (fs.statSync(s).isFile() && filterFn(entry)) {
      fs.copyFileSync(s, d);
      count++;
    }
  }
  return count;
}

function copyVendors() {
  const katexDist = path.join(SITE_TOOLS_NM, "katex", "dist");
  const katexOut = path.join(VENDOR_DST, "katex");
  copyFileChecked(path.join(katexDist, "katex.min.js"), path.join(katexOut, "katex.min.js"));
  copyFileChecked(path.join(katexDist, "katex.min.css"), path.join(katexOut, "katex.min.css"));
  copyFileChecked(
    path.join(katexDist, "contrib", "auto-render.min.js"),
    path.join(katexOut, "auto-render.min.js")
  );
  const fontCount = copyDirFiles(path.join(katexDist, "fonts"), path.join(katexOut, "fonts"));

  const markedSrc = path.join(SITE_TOOLS_NM, "marked", "lib", "marked.umd.js");
  copyFileChecked(markedSrc, path.join(VENDOR_DST, "marked", "marked.umd.js"));

  console.log(`[OK] Copied offline vendor libraries (KaTeX + ${fontCount} fonts + Marked)`);
}

function copyFigures() {
  const n = copyDirFiles(FIGURES_SRC, FIGURES_DST, (f) => f.endsWith(".svg"));
  console.log(`[OK] Copied ${n} SVG figures to docs/figures/`);
}

function bundleNotes() {
  const chapters = CHAPTER_META.map((meta) => {
    const fullPath = path.join(NOTES_DIR, meta.file);
    const fullPathZh = path.join(NOTES_ZH_DIR, meta.file);
    if (!fs.existsSync(fullPath)) {
      throw new Error(`Missing English note chapter: ${fullPath}`);
    }
    if (!fs.existsSync(fullPathZh)) {
      throw new Error(`Missing Chinese note chapter: ${fullPathZh}`);
    }
    const rawMd = fs.readFileSync(fullPath, "utf-8");
    const rawMdZh = fs.readFileSync(fullPathZh, "utf-8");
    // Rewrite relative SVG paths for standalone GitHub Pages docs/ root
    const webMd = rawMd.replace(/\(\.\.\/assets\/figures\//g, "(figures/");
    const webMdZh = rawMdZh.replace(/\(\.\.\/assets\/figures\//g, "(figures/");
    return {
      ...meta,
      id: meta.file.replace(/\.md$/, ""),
      markdown: webMd,
      markdownZh: webMdZh,
    };
  });

  const payload =
    "// Auto-generated by build.mjs — DO NOT EDIT DIRECTLY.\n" +
    `window.PWR_NOTES_DATA = ${JSON.stringify(chapters, null, 2)};\n`;

  ensureDir(DOCS_DIR);
  fs.writeFileSync(path.join(DOCS_DIR, "data.js"), payload, "utf-8");
  fs.writeFileSync(path.join(DOCS_DIR, ".nojekyll"), "", "utf-8");
  console.log(
    `[OK] Bundled ${chapters.length} bilingual EN/ZH chapters into docs/data.js (${Buffer.byteLength(payload).toLocaleString()} bytes)`
  );
}

function main() {
  ensureDir(DOCS_DIR);
  copyVendors();
  copyFigures();
  bundleNotes();
}

main();
