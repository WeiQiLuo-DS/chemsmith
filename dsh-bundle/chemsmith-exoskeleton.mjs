import { existsSync, readFileSync, writeFileSync, copyFileSync, mkdirSync } from "node:fs";
import { join, dirname, resolve, basename } from "node:path";
import { execFile } from "node:child_process";

const MAX_IMAGE_BYTES = 8 * 1024 * 1024;
let chassisRef = null;
let envHomeDir = "";

export function resolvePythonBin(homeDir) {
  const envPy = process.env.CHEMSMITH_PYTHON?.trim();
  if (envPy) return envPy;
  if (homeDir) {
    const venvPy = process.platform === "win32"
      ? join(dirname(homeDir), "chemsmith", "venv", "Scripts", "python.exe")
      : join(dirname(homeDir), "chemsmith", "venv", "bin", "python");
    if (existsSync(venvPy)) return venvPy;
  }
  return process.platform === "win32" ? "python" : "python3";
}

function escapeHtml(value) {
  return String(value ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function runVerify(pythonBin, absCdxml, cwd) {
  return new Promise((done) => {
    execFile(pythonBin, ["-X", "utf8", "-m", "chemsmith", "verify", absCdxml, "--json"], { cwd, timeout: 30000, maxBuffer: 4 * 1024 * 1024 }, (error, stdout, stderr) => {
      done({ error, stdout: String(stdout || ""), stderr: String(stderr || "") });
    });
  });
}

function formatGateStatus(gate, emptyLabel) {
  if (gate == null) return emptyLabel;
  if (Array.isArray(gate)) return gate.every((g) => Boolean(g?.ok)) ? `PASS (${gate.length})` : "FAIL";
  return gate.ok ? "PASS" : "FAIL";
}

function buildPreviewHtml({ label, absCdxml, absPng, absSvg, pngName, svgName, verifyResult }) {
  const overall = verifyResult?.ok ? "PASS" : "FAIL";
  const g1 = formatGateStatus(verifyResult?.gate1, "N/A (not requested)");
  const g2 = formatGateStatus(verifyResult?.gate2, "N/A");
  const g2Errs = Array.isArray(verifyResult?.gate2?.errors) ? verifyResult.gate2.errors.length : 0;
  const imgSrc = pngName || svgName || "";
  const mediaHtml = imgSrc
    ? `<div class="figure"><img src="./${escapeHtml(imgSrc)}" alt="${escapeHtml(label)}" /></div>`
    : `<p class="muted">No PNG or SVG preview file found next to CDXML.</p>`;
  const svgLink = svgName
    ? `<p><strong>SVG:</strong> <a href="./${escapeHtml(svgName)}" target="_blank" rel="noopener">${escapeHtml(absSvg)}</a></p>`
    : "";
  return [
    "<!doctype html>",
    '<html lang="en"><head><meta charset="utf-8" />',
    `<title>${escapeHtml(label)} - ChemSmith Preview</title>`,
    "<style>",
    "body{font-family:system-ui,-apple-system,sans-serif;margin:24px;background:#f8fafc;color:#0f172a;}",
    ".card{max-width:960px;margin:0 auto;background:#fff;border:1px solid #e2e8f0;border-radius:12px;padding:20px;}",
    ".badges{display:flex;gap:10px;flex-wrap:wrap;margin:12px 0;}",
    ".badge{padding:4px 10px;border-radius:999px;font-size:13px;font-weight:600;background:#e2e8f0;}",
    ".ok{background:#ccfbf1;color:#0f766e;}.fail{background:#fee2e2;color:#b91c1c;}",
    ".figure{margin:16px 0;padding:16px;border:1px dashed #cbd5e1;border-radius:8px;text-align:center;background:#fff;}",
    ".figure img{max-width:100%;height:auto;}",
    ".meta{font-size:13px;color:#475569;word-break:break-all;}",
    "</style></head><body><div class=" + '"card"' + ">",
    `<h2>${escapeHtml(label)}</h2>`,
    `<div class="badges">`,
    `<span class="badge ${verifyResult?.ok ? "ok" : "fail"}">Overall: ${escapeHtml(overall)}</span>`,
    `<span class="badge">Gate 1: ${escapeHtml(g1)}</span>`,
    `<span class="badge">Gate 2: ${escapeHtml(g2)} (errors: ${g2Errs})</span>`,
    `</div>`,
    mediaHtml,
    `<div class="meta">`,
    `<p><strong>CDXML:</strong> ${escapeHtml(absCdxml)}</p>`,
    absPng ? `<p><strong>PNG:</strong> ${escapeHtml(absPng)}</p>` : "",
    svgLink,
    `</div></div></body></html>\n`,
  ].filter(Boolean).join("\n");
}

export const roleToolGrants = [
  { id: "chemsmith-worker", roles: ["worker"], allow: ["mcp__chemsmith__*", "skill"] },
  { id: "chemsmith-qa", roles: ["qa"], allow: ["mcp__chemsmith__chem_verify", "mcp__chemsmith__chem_read", "mcp__chemsmith__chem_catalog"] },
  { id: "chemsmith-coordinator", roles: ["coordinator"], allow: ["mcp__chemsmith__chem_catalog", "mcp__chemsmith__chem_read", "mcp__chemsmith__chem_verify"] },
];

const wbChemVerifyTool = {
  name: "wb_chem_verify",
  description: "Verify a rendered .cdxml figure with ChemSmith dual gates, return multimodal PNG inspection data, and optionally register it to workbench /preview.",
  roles: ["coordinator", "worker", "qa"],
  parameters: {
    cdxmlPath: { type: "string", description: "Path to the rendered .cdxml file to verify.", required: true },
    pngPath: { type: "string", description: "Optional path to rendered .png preview for multimodal inspection and lightbox mounting." },
    registerPreview: { type: "boolean", description: "Set true to register and switch the rendered figure into workbench /preview sandbox." },
    label: { type: "string", description: "Short display label shown in /preview version switcher." },
  },
  async execute(args, callCtx) {
    const wsDir = resolve(callCtx?.workspaceDir || process.cwd());
    const rawCdxml = typeof args?.cdxmlPath === "string" ? args.cdxmlPath.trim() : "";
    const absCdxml = rawCdxml ? resolve(wsDir, rawCdxml) : "";
    if (!rawCdxml || !existsSync(absCdxml)) {
      return { ok: false, error: `cdxmlPath not found: ${rawCdxml || "(empty)"}` };
    }

    const pythonBin = resolvePythonBin(envHomeDir);
    const { error, stdout, stderr } = await runVerify(pythonBin, absCdxml, wsDir);
    let verifyResult = null;
    const trimmed = stdout.trim();
    if (trimmed) {
      try { verifyResult = JSON.parse(trimmed); } catch { verifyResult = null; }
    }
    if (!verifyResult) {
      if (error) return { ok: false, error: (stderr || error.message || "chemsmith verify failed").trim(), cdxmlPath: absCdxml };
      verifyResult = { ok: true, raw: trimmed };
    }

    const stem = absCdxml.replace(/\.cdxml$/i, "");
    const rawPng = typeof args?.pngPath === "string" ? args.pngPath.trim() : "";
    const candPng = rawPng ? resolve(wsDir, rawPng) : `${stem}.png`;
    const absPng = existsSync(candPng) ? candPng : null;
    const candSvg = `${stem}.svg`;
    const absSvg = existsSync(candSvg) ? candSvg : null;

    const images = [];
    if (absPng) {
      const buf = readFileSync(absPng);
      if (buf.byteLength <= MAX_PNG_BYTES) {
        images.push({ mimeType: "image/png", base64: buf.toString("base64") });
      }
    }

    let previewRegistered = false;
    if (args?.registerPreview === true) {
      const previewDir = join(wsDir, ".workbench", "preview", "chemsmith");
      mkdirSync(previewDir, { recursive: true });
      const rawSlug = basename(stem).replace(/[^A-Za-z0-9_-]+/g, "_").replace(/^_+|_+$/g, "") || "figure";
      const pngName = absPng ? `${rawSlug}.png` : "";
      const svgName = absSvg ? `${rawSlug}.svg` : "";
      if (absPng) copyFileSync(absPng, join(previewDir, pngName));
      if (absSvg) copyFileSync(absSvg, join(previewDir, svgName));

      const label = (typeof args?.label === "string" && args.label.trim()) ? args.label.trim() : basename(absCdxml);
      const htmlName = `chem_${rawSlug}.html`;
      const htmlContent = buildPreviewHtml({ label, absCdxml, absPng, absSvg, pngName, svgName, verifyResult });
      writeFileSync(join(previewDir, htmlName), htmlContent, "utf8");

      const relEntry = `.workbench/preview/chemsmith/${htmlName}`;
      const versionId = `chem_${rawSlug}`;
      const wbPlan = chassisRef?.getTools?.().find((t) => t.name === "wb_plan");
      if (wbPlan) {
        const planCtx = { actor: "chemsmith", role: "coordinator", workspaceDir: wsDir };
        await wbPlan.execute({ action: "preview", op: "register", versionId, label, filePath: relEntry, entryFile: relEntry }, planCtx);
        await wbPlan.execute({ action: "preview", op: "switch", versionId }, planCtx);
        previewRegistered = true;
      }
    }

    return { ok: Boolean(verifyResult.ok), verifyResult, cdxmlPath: absCdxml, pngPath: absPng, previewRegistered, images };
  },
};

export default {
  id: "chemsmith",
  name: "ChemSmith 化学制图与双阀质检",
  summary: "注册化学画师工位 (worker.chem)、沙盘配图灯箱与立体化学双阀黑盒质检",
  roleToolGrants,
  tools: [wbChemVerifyTool],
  mount(chassis, env) {
    chassisRef = chassis;
    envHomeDir = env?.homeDir || "";
    for (const g of roleToolGrants) {
      chassis.registerRoleToolGrant?.(g);
    }
    chassis.registerRole({
      id: "worker.chem",
      extends: "worker.dev",
      category: "worker",
      name: "化学画师",
      icon: "⚗️",
      color: "#0d9488",
      promptInjection: [
        "你专精学术化学制图：先用 chem_catalog 选定风格与模板，再用 chem_draw 生成 CDXML/SVG/PNG。",
        "出图后务必调用 chem_verify 与 wb_chem_verify 完成双阀质检并肉眼核对 PNG 无重叠或立构错位，随后调 wb_submit 交卷。",
      ].join("\n"),
      tools: { pythonRuntime: true },
      runtime: { isolation: "none", preCheck: [] },
      workflowSteps: [
        "调用 chem_catalog 确认风格预设与可用模板",
        "调用 chem_draw 生成反应式/机理并导出 CDXML/SVG/PNG",
        "调用 chem_verify 与 wb_chem_verify 执行双阀质检并挂载预览",
        "确认图面整洁无碰撞后调用 wb_submit 交卷",
      ],
      rules: [
        "所有化学结构与反应图必须经 ChemSmith 工具生成并产出完整三联文件。",
        "交卷前必须通过 Gate 1 身份与 Gate 2 几何双阀质检并审视 PNG 预览。",
        "禁止手写裸 SVG 或伪造 CDXML 坐标，缺失模板或环境异常时经 wb_sync 上报主控。",
      ],
      qaHint: "使用 wb_chem_verify 复核 CDXML 双阀通过状态并检查多模态 PNG 图面。",
    });
    chassis.contributeState?.("chemsmith", () => ({
      installed: existsSync(resolvePythonBin(envHomeDir)),
      pythonBin: resolvePythonBin(envHomeDir),
      roleId: "worker.chem",
    }));
    return () => {
      chassisRef = null;
    };
  },
};
