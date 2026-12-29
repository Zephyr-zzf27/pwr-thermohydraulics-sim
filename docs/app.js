/**
 * pwr-thermohydraulics-sim — PWR Subchannel, Fuel Conduction & LOFA Solver + Monograph Reader
 *
 * Real-time JavaScript physics engine mirroring the verified Python `thermo/` package:
 *   - IAPWS-IF97 Region 4 T_sat(P) & thermodynamically exact subcooled H2O properties
 *   - HPR1000 17x17 1D subchannel solver (Dittus-Boelter + Thom SNB + Fink UO2 k(T))
 *   - Westinghouse W-3 CHF + Tong non-uniform axial F-factor + MDNBR safety margin
 *   - Coupled LOFA RCP flywheel coastdown + SCRAM + ANS-5.1 decay heat + fuel inertia ODE
 *
 * Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
 */

(function () {
  "use strict";

  // =========================================================================
  // 1. EXACT PHYSICS ENGINE (Parity with Python `thermo/` Package)
  // =========================================================================

  const T_CRIT_K = 647.096;
  const T_CRIT_C = T_CRIT_K - 273.15;
  const H_CRIT = 2087.55;
  const RHO_CRIT = 322.0;

  const IF97_N = [
    0.0,
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
  ];

  const HF_C = [-949.969881836068, -253.84886095423758, -1941.0955668311615];
  const HG_C = [973.4656942183483, 2597.646262678011, -3695.4276084590106];
  const RHOF_C = [233.5678884181988, 2084.9253338437916, -1867.314321135397];

  const CP_C0 = 3.9719109333311033;
  const CP_C1 = 92.85016448230378;
  const CP_C2 = 1247.3101799879091;
  const TC_PSHIFT = 1.15;
  const RHO_SUB = [8.527174791540938, 2.7560718816694774, -0.1315492417932238];
  const MU_C = [88.86482893049376, -37.026722006023924, -3.3139496970967954, -21.696816564474776];
  const K_C = [0.5602950447521595, -0.17513240286810483, -0.11283867230116072, -0.10683003015923284];

  // 8-pt Gauss-Legendre on [0, 1]
  const GL8_X = [
    0.019855071751231884, 0.10166676129318663, 0.2372337950418355, 0.4082826787521751,
    0.5917173212478249, 0.7627662049581645, 0.8983332387068134, 0.9801449282487681,
  ];
  const GL8_W = [
    0.05061426814518813, 0.11119051722668723, 0.15685332293894364, 0.18134189168918099,
    0.18134189168918099, 0.15685332293894364, 0.11119051722668723, 0.05061426814518813,
  ];

  // Reference HPR1000 17x17 Geometry Constants
  const BASE_CORE = {
    thermalPowerMW: 3050.0,
    fuelHeatFrac: 0.974,
    nRods: 177 * 264, // 46,728
    H: 3.66,
    pitch: 0.0126,
    cladOD: 0.00950,
    cladThick: 0.00057,
    gapThick: 0.000085,
    coreFlowNominal: 14800.0,
    fDeltaH: 1.55,
    fQEng: 1.03,
    fDhEng: 1.03,
    hGap: 6000.0,
    tauPump: 11.0,
    naturalCircFrac: 0.06,
    tauFuel: 3.81,
  };
  BASE_CORE.rCo = 0.5 * BASE_CORE.cladOD;
  BASE_CORE.rCi = BASE_CORE.rCo - BASE_CORE.cladThick;
  BASE_CORE.rFuel = BASE_CORE.rCi - BASE_CORE.gapThick;
  BASE_CORE.flowArea = BASE_CORE.pitch ** 2 - 0.25 * Math.PI * BASE_CORE.cladOD ** 2;
  BASE_CORE.wettedPerim = Math.PI * BASE_CORE.cladOD;
  BASE_CORE.Dh = (4.0 * BASE_CORE.flowArea) / BASE_CORE.wettedPerim;

  function saturationTemperature(pMPa) {
    const p = Math.min(Math.max(pMPa, 0.1), 22.064);
    if (p >= 22.064) return T_CRIT_C;
    const b = Math.pow(p, 0.25);
    const n = IF97_N;
    const E = b * b + n[3] * b + n[6];
    const F = n[1] * b * b + n[4] * b + n[7];
    const G = n[2] * b * b + n[5] * b + n[8];
    const D = (2 * G) / (-F - Math.sqrt(Math.max(F * F - 4 * E * G, 0)));
    const tK = 0.5 * (n[10] + D - Math.sqrt(Math.max((n[10] + D) ** 2 - 4 * (n[9] + n[10] * D), 0)));
    return tK - 273.15;
  }

  function evalScaling(yc, c, tau) {
    const t13 = Math.cbrt(tau);
    return yc + c[0] * t13 + c[1] * t13 * t13 + c[2] * tau;
  }

  function saturationProps(pMPa) {
    const tSat = saturationTemperature(pMPa);
    const tau = Math.max(1.0 - (tSat + 273.15) / T_CRIT_K, 1e-9);
    const hf = evalScaling(H_CRIT, HF_C, tau);
    const hg = evalScaling(H_CRIT, HG_C, tau);
    const hfg = Math.max(hg - hf, 1.0);
    const rhof = evalScaling(RHO_CRIT, RHOF_C, tau);
    return { tSat, hf, hg, hfg, rhof };
  }

  function cpSubcooled(pMPa, tempC, tSat) {
    const tEff = Math.min(tempC, tSat);
    const tcEff = T_CRIT_C + TC_PSHIFT * (pMPa - 15.5);
    const u = Math.max(tcEff - tEff, 10.0);
    return CP_C0 + CP_C1 / u + CP_C2 / (u * u);
  }

  function enthalpySubcooled(pMPa, tempC, sat) {
    const tEff = Math.min(tempC, sat.tSat);
    const tcEff = T_CRIT_C + TC_PSHIFT * (pMPa - 15.5);
    const u = Math.max(tcEff - tEff, 10.0);
    const uSat = Math.max(tcEff - sat.tSat, 10.0);
    const intCp = CP_C0 * (u - uSat) + CP_C1 * Math.log(u / uSat) + CP_C2 * (1 / uSat - 1 / u);
    return sat.hf - intCp;
  }

  function tempFromEnthalpy(pMPa, hKj, sat) {
    const xe = (hKj - sat.hf) / sat.hfg;
    if (hKj >= sat.hf) return { tb: sat.tSat, xe };
    let t = Math.max(120, Math.min(sat.tSat, sat.tSat - (sat.hf - hKj) / 5.6));
    for (let it = 0; it < 20; it++) {
      const err = enthalpySubcooled(pMPa, t, sat) - hKj;
      if (Math.abs(err) < 1e-7) break;
      t = Math.max(100, Math.min(sat.tSat, t - err / cpSubcooled(pMPa, t, sat.tSat)));
    }
    return { tb: t, xe };
  }

  function fluidProps(pMPa, tempC, sat) {
    const tEff = Math.min(tempC, sat.tSat);
    const sub = Math.max(sat.tSat - tempC, 0);
    const pScale = 1.0 - 0.014 * (pMPa - 15.5);
    const rho = sat.rhof + Math.max(pScale * (RHO_SUB[0] * Math.sqrt(sub) + RHO_SUB[1] * sub + RHO_SUB[2] * sub * Math.sqrt(sub)), 0);
    const cp = cpSubcooled(pMPa, tEff, sat.tSat);
    const x = (tEff - 300.0) / 100.0;
    const mu = Math.max((MU_C[0] + MU_C[1] * x + MU_C[2] * x * x + MU_C[3] * x * x * x) * (1 + 0.0035 * (pMPa - 15.5)), 40) * 1e-6;
    const k = Math.max((K_C[0] + K_C[1] * x + K_C[2] * x * x + K_C[3] * x * x * x) * (1 + 0.0028 * (pMPa - 15.5)), 0.32);
    const pr = (cp * 1000.0 * mu) / k;
    return { rho, cp, mu, k, pr };
  }

  function uo2K(tempC) {
    const tK = Math.max(tempC + 273.15, 300.0);
    const ts = tK / 1000.0;
    return 100.0 / (7.5408 + 17.692 * ts + 3.6142 * ts * ts) + (6400.0 / Math.pow(ts, 2.5)) * Math.exp(-16.35 / ts);
  }

  function zr4K(tempC) {
    const tK = Math.max(tempC + 273.15, 300.0);
    return 12.767 - 5.4348e-4 * tK + 8.9818e-6 * tK * tK - 1.5477e-9 * tK * tK * tK;
  }

  function uo2Integral(tLow, tHigh) {
    if (tHigh <= tLow) return 0;
    const dt = tHigh - tLow;
    let sum = 0;
    for (let i = 0; i < 8; i++) {
      sum += GL8_W[i] * uo2K(tLow + dt * GL8_X[i]);
    }
    return dt * sum;
  }

  function solveUo2Temp(tSurf, targetInt) {
    if (targetInt <= 0) return tSurf;
    let t = tSurf + targetInt / 3.0;
    for (let it = 0; it < 18; it++) {
      const err = uo2Integral(tSurf, t) - targetInt;
      if (Math.abs(err) < 1e-4) break;
      t = Math.max(tSurf, t - err / uo2K(t));
    }
    return t;
  }

  // Lanczos approximation for Gamma(z) (needed for F_z > pi/2 axial shape)
  function gammaFn(z) {
    const p = [
      676.5203681218851, -1259.1392167224028, 771.32342877765313,
      -176.61502916214059, 12.507343278686905, -0.13857109526572012,
      9.9843695780195716e-6, 1.5056327351493116e-7,
    ];
    let x = 0.99999999999980993;
    const zm1 = z - 1;
    for (let i = 0; i < p.length; i++) x += p[i] / (zm1 + i + 1);
    const t = zm1 + p.length - 0.5;
    return Math.sqrt(2 * Math.PI) * Math.pow(t, zm1 + 0.5) * Math.exp(-t) * x;
  }

  function computeAxialShape(zArr, H, fz) {
    const n = zArr.length;
    const shape = new Float64Array(n);
    if (Math.abs(fz - 1.0) < 1e-5) {
      shape.fill(1.0);
      return shape;
    }
    const halfPi = 0.5 * Math.PI;
    let He = H;
    let gamma = 1.0;
    if (fz <= halfPi + 1e-8) {
      let lo = 1e-6, hi = halfPi;
      for (let i = 0; i < 45; i++) {
        const mid = 0.5 * (lo + hi);
        if (mid / Math.sin(mid) < fz) lo = mid;
        else hi = mid;
      }
      He = (halfPi * H) / (0.5 * (lo + hi));
    } else {
      let lo = 1.0, hi = 18.0;
      for (let i = 0; i < 45; i++) {
        const mid = 0.5 * (lo + hi);
        const meanVal = gammaFn(0.5 * (mid + 1)) / (Math.sqrt(Math.PI) * gammaFn(0.5 * mid + 1));
        if (1 / meanVal < fz) lo = mid;
        else hi = mid;
      }
      gamma = 0.5 * (lo + hi);
    }

    let trapSum = 0;
    for (let i = 0; i < n; i++) {
      const arg = (Math.PI * (zArr[i] - 0.5 * H)) / He;
      shape[i] = fz * Math.pow(Math.max(Math.cos(arg), 0), gamma);
      if (i > 0) trapSum += 0.5 * (shape[i - 1] + shape[i]) * (zArr[i] - zArr[i - 1]);
    }
    const norm = trapSum / H;
    for (let i = 0; i < n; i++) shape[i] /= norm;
    return shape;
  }

  function ans51Decay(tAfterScram) {
    const t = Math.max(tAfterScram, 0);
    const terms = [
      [0.0115, 0.35],
      [0.0145, 0.045],
      [0.0155, 0.0055],
      [0.0140, 0.00055],
      [0.0105, 0.000035],
    ];
    let s = 0;
    for (const [a, l] of terms) s += a * Math.exp(-l * t);
    return s;
  }

  /**
   * Full 1D PWR Subchannel + W-3 CHF + Tong F-Factor Solver (runs in < 1.2 ms in JS!)
   */
  function solveCoreState(params) {
    const N = 81;
    const H = BASE_CORE.H;
    const z = new Float64Array(N);
    for (let i = 0; i < N; i++) z[i] = (H * i) / (N - 1);

    const shape = computeAxialShape(z, H, params.fz);
    const powerMW = BASE_CORE.thermalPowerMW * (params.powerPct / 100.0);
    const coreFlow = Math.max(BASE_CORE.coreFlowNominal * (params.flowPct / 100.0), 80.0);
    const mDotCh = coreFlow / BASE_CORE.nRods;
    const G = mDotCh / BASE_CORE.flowArea;
    const qAvg = (powerMW * 1e6 * BASE_CORE.fuelHeatFrac) / (BASE_CORE.nRods * H);

    const multRod = params.hotChannel ? BASE_CORE.fDeltaH * BASE_CORE.fQEng : 1.0;
    const multEnth = params.hotChannel ? BASE_CORE.fDeltaH * BASE_CORE.fDhEng : 1.0;

    const sat = saturationProps(params.pressureMPa);
    const hIn = enthalpySubcooled(params.pressureMPa, params.tInC, sat);

    const qPrime = new Float64Array(N);
    const qFlux = new Float64Array(N);
    const hBulk = new Float64Array(N);
    const xEq = new Float64Array(N);
    const tBulk = new Float64Array(N);
    const tCo = new Float64Array(N);
    const tCi = new Float64Array(N);
    const tFs = new Float64Array(N);
    const tCl = new Float64Array(N);
    const boilFlag = new Uint8Array(N);

    hBulk[0] = hIn;
    for (let i = 0; i < N; i++) {
      qPrime[i] = qAvg * multRod * shape[i];
      qFlux[i] = qPrime[i] / BASE_CORE.wettedPerim;
      if (i > 0) {
        const qpPrev = qAvg * multEnth * shape[i - 1];
        const qpCurr = qAvg * multEnth * shape[i];
        hBulk[i] = hBulk[i - 1] + (0.5 * (qpPrev + qpCurr) * (z[i] - z[i - 1])) / (1000.0 * mDotCh);
      }
    }

    const lnClad = Math.log(BASE_CORE.rCo / BASE_CORE.rCi);
    let onbZ = null;
    let maxTcl = 0, idxPeak = Math.floor(N / 2);
    let maxTco = 0;
    let maxQPrime = 0;

    for (let i = 0; i < N; i++) {
      const { tb, xe } = tempFromEnthalpy(params.pressureMPa, hBulk[i], sat);
      tBulk[i] = tb;
      xEq[i] = xe;
      const fl = fluidProps(params.pressureMPa, tb, sat);
      const Re = Math.max((G * BASE_CORE.Dh) / fl.mu, 100);
      const Nu = Re < 2300 ? 4.36 : 0.023 * Math.pow(Re, 0.8) * Math.pow(fl.pr, 0.4);
      const htc1p = (Nu * fl.k) / BASE_CORE.Dh;

      const tCo1p = tb + qFlux[i] / htc1p;
      const qMW = Math.max(qFlux[i] / 1e6, 0);
      const dtThom = qMW > 0 ? 22.65 * Math.sqrt(qMW) * Math.exp(-params.pressureMPa / 8.7) : 0;
      const tCoBoil = sat.tSat + dtThom;

      if (xe >= 0) {
        tCo[i] = tCoBoil;
        boilFlag[i] = 2;
        if (onbZ === null) onbZ = z[i];
      } else if (tCo1p > tCoBoil) {
        tCo[i] = tCoBoil;
        boilFlag[i] = 1;
        if (onbZ === null) onbZ = z[i];
      } else {
        tCo[i] = tCo1p;
        boilFlag[i] = 0;
      }

      // Cladding conduction (2-step Picard)
      let kc = zr4K(tCo[i]);
      let dtClad = (qPrime[i] * lnClad) / (2 * Math.PI * kc);
      kc = zr4K(tCo[i] + 0.5 * dtClad);
      dtClad = (qPrime[i] * lnClad) / (2 * Math.PI * kc);
      tCi[i] = tCo[i] + dtClad;

      // Gap drop
      tFs[i] = tCi[i] + qPrime[i] / (2 * Math.PI * BASE_CORE.rFuel * BASE_CORE.hGap);

      // UO2 conductivity integral
      tCl[i] = solveUo2Temp(tFs[i], qPrime[i] / (4 * Math.PI));

      if (tCl[i] > maxTcl) {
        maxTcl = tCl[i];
        idxPeak = i;
      }
      if (tCo[i] > maxTco) maxTco = tCo[i];
      if (qPrime[i] > maxQPrime) maxQPrime = qPrime[i];
    }

    // W-3 Equivalent Uniform CHF + Tong Non-Uniform F-Factor
    const pPsia = params.pressureMPa * 145.03773773;
    const gM = Math.max((G * 737.33811) / 1e6, 0.15);
    const deIn = BASE_CORE.Dh * 39.37007874;
    const hfBtu = sat.hf * 0.429922614;
    const hinBtu = hIn * 0.429922614;
    const termD = 0.2664 + 0.8357 * Math.exp(-3.151 * deIn);
    const termIn = 0.8258 + 0.000794 * Math.max(hfBtu - hinBtu, 0);
    const lowFlowScale = G < 1000.0 ? Math.pow(Math.max(G / 1000.0, 0.05), 0.35) : 1.0;

    const qChfEU = new Float64Array(N);
    const tongF = new Float64Array(N);
    const qChfNU = new Float64Array(N);
    const dnbr = new Float64Array(N);

    let mdnbr = Infinity, mdnbrIdx = Math.floor(N * 0.7);
    const qPeakFlux = qFlux[idxPeak];

    for (let i = 0; i < N; i++) {
      const xeEff = Math.min(Math.max(xEq[i], -0.45), 0.55);
      const termP =
        (2.022 - 0.0004302 * pPsia) +
        (0.1722 - 0.0000984 * pPsia) * Math.exp((18.177 - 0.004129 * pPsia) * xeEff);
      const termG = (0.1484 - 1.596 * xeEff + 0.1729 * xeEff * Math.abs(xeEff)) * gM + 1.037;
      const termX = 1.157 - 0.869 * xeEff;
      qChfEU[i] = Math.max(termP * termG * termX * termD * termIn * 3.154590745e6 * lowFlowScale, 8e4);

      if (i === 0 || qFlux[i] <= 1e-3) {
        tongF[i] = 1.0;
      } else {
        const oneMinusX = Math.min(Math.max(1.0 - xEq[i], 0.12), 1.5);
        const cIn = (0.15 * Math.pow(oneMinusX, 4.31)) / Math.pow(Math.max(gM, 0.2), 0.478);
        const ci = cIn * 39.37007874;
        const zi = z[i];
        const invC = 1.0 / ci;
        let totalInt = 0;
        for (let k = 0; k < i; k++) {
          const dz = z[k + 1] - z[k];
          const q0 = qFlux[k], q1 = qFlux[k + 1];
          const slope = (q1 - q0) / dz;
          const e0 = Math.exp(-ci * (zi - z[k]));
          const e1 = Math.exp(-ci * (zi - z[k + 1]));
          totalInt += invC * (q1 * e1 - q0 * e0) - invC * invC * slope * (e1 - e0);
        }
        const denom = qFlux[i] * (1.0 - Math.exp(-ci * zi));
        tongF[i] = denom > 1e-9 ? Math.min(Math.max((ci * totalInt) / denom, 0.45), 2.5) : 1.0;
      }

      qChfNU[i] = qChfEU[i] / tongF[i];
      dnbr[i] = qChfNU[i] / Math.max(qFlux[i], 1.0);
      if (qFlux[i] > 0.05 * qPeakFlux && dnbr[i] < mdnbr) {
        mdnbr = dnbr[i];
        mdnbrIdx = i;
      }
    }

    const status = mdnbr < 1.3 ? "DNB_BREACH" : mdnbr < 1.6 ? "CAUTION" : "NOMINAL";
    return {
      N, z, qPrime, qFlux, hBulk, xEq, tBulk, tCo, tCi, tFs, tCl, boilFlag,
      qChfEU, tongF, qChfNU, dnbr,
      tSat: sat.tSat,
      onbZ,
      G,
      powerMW,
      maxTcl,
      maxTco,
      maxQPrime,
      idxPeak,
      mdnbr,
      mdnbrIdx,
      mdnbrZ: z[mdnbrIdx],
      mdnbrRel: z[mdnbrIdx] / H,
      outletSubcool: sat.tSat - tBulk[N - 1],
      outletTemp: tBulk[N - 1],
      outletXe: xEq[N - 1],
      status,
    };
  }

  // =========================================================================
  // 2. BILINGUAL I18N DICTIONARY (EN / ZH)
  // =========================================================================

  const I18N = {
    en: {
      pageTitle: "HPR1000 PWR Thermal-Hydraulics & DNBR Analysis | Zefeng Zhang",
      brandTitle: "HPR1000 PWR Thermal-Hydraulics",
      brandSub: "Yu Ping'an · Yan Changqi · Todreas–Kazimi · IAPWS-IF97 · W-3",
      tabSim: "Subchannel & LOFA Solver",
      tabReader: "Monograph Notes (08)",
      portalLink: "Portal ↗",
      themeTitle: "Toggle Light / Dark Theme",
      gMdnbrLabel: "MDNBR (W-3 + Tong F)",
      gFuelLabel: "Peak UO₂ Centerline",
      gCladLabel: "Peak Cladding Temp",
      gSubcoolLabel: "Outlet Subcooling ΔT",
      consoleTitle: "Primary Loop Parameters",
      preNominal: "HPR1000 Nominal",
      preOverpower: "125% Overpower",
      preDepress: "12.5 MPa Depress.",
      prePeaked: "High Peak (Fz 1.68)",
      slPower: "Core Thermal Power",
      slPressure: "System Pressure P",
      slFlow: "Primary Coolant Flow",
      slTin: "Core Inlet Temp T_in",
      slFz: "Axial Peaking F_z",
      channelMode: "Channel Model",
      chHot: "Hot (FΔH 1.55)",
      chAvg: "Avg (1.00)",
      emergTitle: "LOFA & SCRAM Transient",
      chkAutoScram: "Auto RPS Low-Flow SCRAM (1.8 s)",
      btnLofaSub: "RCP Pump Trip",
      btnScramSub: "Rod Drop -10$",
      btnReset: "Reset Nominal Steady State",
      telFlow: "RCP Flow",
      telNuc: "Nuc Power",
      telFlux: "Pin Flux",
      vizPinTitle: "Radial Fuel Pin Cross-Section",
      vizAxialTitle: "Axial Temperature Profiles T(z)",
      vizAxialHint: "Inspect elevation z",
      vizDnbrTitle: "W-3 Critical Heat Flux & DNBR(z) Margin",
      vizTransTitle: "LOFA & SCRAM Transient Response",
      modeAxialDnbr: "Axial DNBR & CHF",
      modeTransient: "LOFA Transient Trace",
      pinTclLbl: "T_cl (UO₂)",
      pinTfsLbl: "T_fs (Gap)",
      pinTcoLbl: "T_co (Zr-4)",
      pinTbLbl: "T_b (H₂O)",
      searchPlaceholder: "Filter chapters, W-3, LOFA, Dittus-Boelter...",
      noMatchingCh: "No matching chapters found.",
      prevCh: "← Previous Chapter",
      nextCh: "Next Chapter →",
      themeLight: "Light",
      themeDark: "Dark",
      statusNominal: "NOMINAL",
      statusCaution: "CAUTION",
      statusBreach: "DNB BREACH",
      statusScram: "SCRAMMED",
      statusLofa: "LOFA ACTIVE",
      badgeFilmBoil: "FILM BOIL",
      badgeSnb: "SNB",
      badgeSinglePhase: "1-PHASE",
      satPrefix: "SAT",
      elevCursor: "Cursor",
      elevPeak: "Peak",
      pinCoreCenter: "UO₂ r = 0",
      regFilmBoil: "DNB FILM BOILING",
      regSnb: "SUBCOOLED BOILING",
      regSinglePhase: "SINGLE-PHASE CONVECTION",
      axYLabel: "T [°C]",
      axLegTcl: "T_cl",
      axLegTfs: "T_fs",
      axLegTci: "T_ci",
      axLegTco: "T_co",
      axLegTb: "T_b",
      axLegTsat: "T_sat",
      axOnbPrefix: "ONB",
      axMeltLabel: "UO₂ Melt 2800 °C",
      axXLabel: "Axial Elevation z [m]",
      dnbrLegDnbr: "DNBR(z)",
      dnbrLegChf: "q''_CHF (W-3)",
      dnbrLegFlux: "q''(z)",
      dnbrLimitLabel: "NRC / NNSA Limit = 1.30",
      dnbrMidplane: "Midplane z/H = 0.50",
      transLegFlow: "Flow %",
      transLegNuc: "Nuc Pwr %",
      transLegFlux: "Pin Flux % (τ_f)",
      transLegMdnbr: "MDNBR (Right)",
      transLimitLabel: "MDNBR Limit = 1.30",
      transXLabel: "Transient Time t [s]",
      transEmptyHint: "Select LOFA or SCRAM in Section 02 to record transient response.",
      lightboxAlt: "Enlarged vector figure",
      footerAuthor: "Zefeng Zhang (张泽峰 · Zephyr-zzf27)",
      footerAffil: "Harbin Engineering University · Nuclear Engineering & Nuclear Technology (2025)",
      footerRepo: "Repository",
      footerLicense: "MIT License 2026",
    },
    zh: {
      pageTitle: "华龙一号压水堆热工水力与 DNBR 安全分析 | 张泽峰",
      brandTitle: "华龙一号 压水堆热工水力分析",
      brandSub: "于平安《核反应堆热工分析》· 阎昌琪《船用核动力装置》· IAPWS-IF97 · W-3",
      tabSim: "子通道与失流瞬态求解器",
      tabReader: "专题讲义 (08)",
      portalLink: "个人主页 ↗",
      themeTitle: "切换浅色 / 深色主题",
      gMdnbrLabel: "最小偏离泡核沸腾比 MDNBR",
      gFuelLabel: "UO₂ 燃料中心峰值温度",
      gCladLabel: "包壳峰值温度 PCT",
      gSubcoolLabel: "出口过冷度 ΔT_sub",
      consoleTitle: "一回路运行参数",
      preNominal: "华龙一号额定工况",
      preOverpower: "125% 超功率工况",
      preDepress: "12.5 MPa 失压工况",
      prePeaked: "高轴向峰因子 (1.68)",
      slPower: "堆芯热功率",
      slPressure: "一回路系统压力 P",
      slFlow: "主冷却剂流量",
      slTin: "堆芯入口温度 T_in",
      slFz: "轴向功率峰因子 F_z",
      channelMode: "子通道模型",
      chHot: "热通道 (1.55)",
      chAvg: "平均通道 (1.00)",
      emergTitle: "LOFA 失流与停堆瞬态",
      chkAutoScram: "低流量自动紧急停堆 (1.8 s)",
      btnLofaSub: "主泵断电惰转",
      btnScramSub: "控制棒落棒 -10$",
      btnReset: "恢复额定稳态工况",
      telFlow: "主泵流量",
      telNuc: "核裂变功率",
      telFlux: "棒面热流",
      vizPinTitle: "燃料棒径向温度场剖面",
      vizAxialTitle: "堆芯轴向温度分布 T(z)",
      vizAxialHint: "悬停查看高度 z 数据",
      vizDnbrTitle: "W-3 临界热流密度与 DNBR(z) 裕量",
      vizTransTitle: "LOFA 失流与停堆瞬态响应曲线",
      modeAxialDnbr: "轴向 DNBR 与 CHF",
      modeTransient: "LOFA 瞬态曲线",
      pinTclLbl: "中心 T_cl (UO₂)",
      pinTfsLbl: "芯表 T_fs (气隙)",
      pinTcoLbl: "包壳 T_co (锆-4)",
      pinTbLbl: "主流 T_b (水)",
      searchPlaceholder: "筛选章节、泡核沸腾、W-3、Dittus-Boelter、失流事故...",
      noMatchingCh: "未找到匹配的讲义章节。",
      prevCh: "← 上一章",
      nextCh: "下一章 →",
      themeLight: "浅色",
      themeDark: "深色",
      statusNominal: "运行正常",
      statusCaution: "裕量预警",
      statusBreach: "DNB 越限",
      statusScram: "紧急停堆",
      statusLofa: "失流惰转中",
      badgeFilmBoil: "膜态沸腾",
      badgeSnb: "过冷沸腾",
      badgeSinglePhase: "单相对流",
      satPrefix: "饱和",
      elevCursor: "光标",
      elevPeak: "峰值",
      pinCoreCenter: "UO₂ 中心 r = 0",
      regFilmBoil: "DNB 膜态沸腾",
      regSnb: "过冷泡核沸腾",
      regSinglePhase: "单相强迫对流",
      axYLabel: "温度 °C",
      axLegTcl: "芯心",
      axLegTfs: "芯表",
      axLegTci: "壳内",
      axLegTco: "壳外",
      axLegTb: "主流",
      axLegTsat: "饱和",
      axOnbPrefix: "沸腾起始",
      axMeltLabel: "UO₂ 熔点限值 2800 °C",
      axXLabel: "堆芯轴向高度 z [m]",
      dnbrLegDnbr: "DNBR(z) 裕量",
      dnbrLegChf: "临界热流 q''_CHF (W-3)",
      dnbrLegFlux: "实际热流 q''(z)",
      dnbrLimitLabel: "NRC / NNSA 安全限值 = 1.30",
      dnbrMidplane: "堆芯中平面 z/H = 0.50",
      transLegFlow: "主泵流量 %",
      transLegNuc: "核裂变功率 %",
      transLegFlux: "棒面热流 % (τ_f)",
      transLegMdnbr: "MDNBR (右轴)",
      transLimitLabel: "MDNBR 安全限值 = 1.30",
      transXLabel: "瞬态演化时间 t [s]",
      transEmptyHint: "请在左侧 02 节点击 LOFA 或 SCRAM 以记录瞬态响应曲线。",
      lightboxAlt: "放大查看矢量图件",
      footerAuthor: "张泽峰 (Zefeng Zhang · Zephyr-zzf27)",
      footerAffil: "哈尔滨工程大学核科学与技术学院 · 核工程与核技术专业（2025 级）",
      footerRepo: "源码仓库",
      footerLicense: "MIT 开源协议 2026",
    },
  };

  function resolveInitialLang() {
    const q = new URLSearchParams(window.location.search).get("lang");
    if (q === "zh" || q === "en") return q;
    try {
      const saved = localStorage.getItem("pwr_lang");
      if (saved === "zh" || saved === "en") return saved;
    } catch {}
    return "en";
  }

  // =========================================================================
  // 3. APPLICATION & TRANSIENT STATE
  // =========================================================================

  const state = {
    lang: resolveInitialLang(),
    theme: "light",
    activeTab: "sim",
    dnbrViewMode: "axial", // "axial" | "transient"
    // Steady slider targets
    powerPct: 100,
    pressureMPa: 15.5,
    flowPct: 100,
    tInC: 291.5,
    fz: 1.45,
    hotChannel: true,
    // Interactive hover state
    hoverZIndex: null,
    dnbrHoverIdx: null,
    // Live transient simulator state
    transient: {
      active: false,
      lofaTriggered: false,
      scramTriggered: false,
      tSim: 0,
      tLofa: null,
      tScram: null,
      flowFrac: 1.0,
      nucPowerFrac: 1.0,
      surfFluxFrac: 1.0,
      cladDnbBoost: 0.0,
      basePowerPct: 100,
      baseFlowPct: 100,
      history: [], // {t, flow, nuc, flux, mdnbr, pct, tfuel}
    },
    // Current solved core state
    core: null,
    // Particles for animated coolant & boiling bubbles
    particles: [],
    bubbles: [],
    // Reader state
    chapterIdx: 0,
    searchQuery: "",
  };

  // Initialize coolant flow particles & boiling bubbles
  for (let i = 0; i < 42; i++) {
    state.particles.push({
      angle: Math.random() * Math.PI * 2,
      rFrac: 0.72 + Math.random() * 0.25,
      phase: Math.random(),
      speed: 0.6 + Math.random() * 0.6,
    });
  }
  for (let i = 0; i < 36; i++) {
    state.bubbles.push({
      angle: Math.random() * Math.PI * 2,
      life: Math.random(),
      size: 1.8 + Math.random() * 2.8,
      drift: (Math.random() - 0.5) * 0.3,
    });
  }

  // =========================================================================
  // 4. DOM REFERENCES & HELPERS
  // =========================================================================

  const $ = (id) => document.getElementById(id);

  const els = {
    globalStatusPill: $("globalStatusPill"),
    tabBtnSim: $("tabBtnSim"),
    tabBtnReader: $("tabBtnReader"),
    viewSim: $("viewSim"),
    viewReader: $("viewReader"),
    langToggle: $("langToggle"),
    themeToggle: $("themeToggle"),
    portalBackLink: $("portalBackLink"),
    footerPortalLink: $("footerPortalLink"),
    // Sliders
    slPower: $("slPower"),
    slPressure: $("slPressure"),
    slFlow: $("slFlow"),
    slTin: $("slTin"),
    slFz: $("slFz"),
    outPower: $("outPower"),
    outPressure: $("outPressure"),
    outFlow: $("outFlow"),
    outTin: $("outTin"),
    outFz: $("outFz"),
    metaPowerMw: $("metaPowerMw"),
    btnChHot: $("btnChHot"),
    btnChAvg: $("btnChAvg"),
    // Emergency actions
    chkAutoScram: $("chkAutoScram"),
    btnTriggerLofa: $("btnTriggerLofa"),
    btnScram: $("btnScram"),
    btnReset: $("btnReset"),
    transientClock: $("transientClock"),
    telFlow: $("telFlow"),
    telNuc: $("telNuc"),
    telFlux: $("telFlux"),
    // Gauges
    cardMdnbr: $("cardMdnbr"),
    arcMdnbr: $("arcMdnbr"),
    ringTxtMdnbr: $("ringTxtMdnbr"),
    badgeMdnbr: $("badgeMdnbr"),
    valMdnbr: $("valMdnbr"),
    subMdnbr: $("subMdnbr"),
    cardFuel: $("cardFuel"),
    arcFuel: $("arcFuel"),
    ringTxtFuel: $("ringTxtFuel"),
    badgeFuel: $("badgeFuel"),
    valFuel: $("valFuel"),
    subFuel: $("subFuel"),
    cardClad: $("cardClad"),
    arcClad: $("arcClad"),
    ringTxtClad: $("ringTxtClad"),
    badgeClad: $("badgeClad"),
    valClad: $("valClad"),
    subClad: $("subClad"),
    cardSubcool: $("cardSubcool"),
    arcSubcool: $("arcSubcool"),
    ringTxtSubcool: $("ringTxtSubcool"),
    badgeSubcool: $("badgeSubcool"),
    valSubcool: $("valSubcool"),
    subSubcool: $("subSubcool"),
    // Pin footer
    pinElevLabel: $("pinElevLabel"),
    pTcl: $("pTcl"),
    pTfs: $("pTfs"),
    pTco: $("pTco"),
    pTb: $("pTb"),
    // Canvases
    canvasPin: $("canvasPin"),
    canvasAxial: $("canvasAxial"),
    canvasDnbr: $("canvasDnbr"),
    axialHud: $("axialHud"),
    dnbrHud: $("dnbrHud"),
    dnbrPanelTitle: $("dnbrPanelTitle"),
    btnModeDnbr: $("btnModeDnbr"),
    btnModeTrans: $("btnModeTrans"),
    // Reader
    noteSearch: $("noteSearch"),
    chapterList: $("chapterList"),
    readerBreadcrumb: $("readerBreadcrumb"),
    readerReadTime: $("readerReadTime"),
    readerBody: $("readerBody"),
    btnPrevCh: $("btnPrevCh"),
    btnNextCh: $("btnNextCh"),
    lightbox: $("lightbox"),
    lightboxImg: $("lightboxImg"),
  };

  function getPalette() {
    const isLight = state.theme === "light";
    return {
      bg: isLight ? "#FAF9F6" : "#14171D",
      panel: isLight ? "#FFFFFF" : "#171A21",
      axis: isLight ? "#1F2937" : "#9BA3B0",
      grid: isLight ? "#ECE9E2" : "#262B35",
      border: isLight ? "#D8D4CA" : "#323845",
      text: isLight ? "#16181D" : "#ECEEF2",
      textSec: isLight ? "#4B5563" : "#A9B1BF",
      muted: isLight ? "#6B7280" : "#7B8494",
      prussian: isLight ? "#123B5D" : "#7DA6D6",
      terracotta: isLight ? "#9A3412" : "#D98A54",
      ochre: isLight ? "#B45309" : "#D49A4A",
      pine: isLight ? "#1F6E5C" : "#5BA896",
      violet: isLight ? "#5B4B8A" : "#9D8EC7",
      crimson: isLight ? "#B91C1C" : "#DC6B6B",
      steel: isLight ? "#475569" : "#8B95A5",
      waterFill: isLight ? "#EEF4F9" : "#1A2533",
      gapFill: isLight ? "#E8E5DD" : "#0F1218",
      dangerFill: isLight ? "rgba(185, 28, 28, 0.08)" : "rgba(220, 107, 107, 0.14)",
      boilFill: isLight ? "rgba(185, 28, 28, 0.05)" : "rgba(220, 107, 107, 0.08)",
      calloutBg: isLight ? "rgba(255, 255, 255, 0.96)" : "rgba(23, 26, 33, 0.96)",
      dotStroke: isLight ? "#FFFFFF" : "#171A21",
    };
  }

  function drawRoundedRect(ctx, x, y, w, h, r) {
    const rad = Math.min(r, w * 0.5, h * 0.5);
    ctx.beginPath();
    ctx.moveTo(x + rad, y);
    ctx.arcTo(x + w, y, x + w, y + h, rad);
    ctx.arcTo(x + w, y + h, x, y + h, rad);
    ctx.arcTo(x, y + h, x, y, rad);
    ctx.arcTo(x, y, x + w, y, rad);
    ctx.closePath();
  }

  function setupCanvas(canvas) {
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = Math.max(Math.round(rect.width), 200);
    const h = Math.max(Math.round(rect.height), 160);
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr);
      canvas.height = Math.round(h * dpr);
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, w, h };
  }

  // =========================================================================
  // 5. SIMULATION UPDATE & GAUGE RENDERING
  // =========================================================================

  function effectiveParams() {
    const tr = state.transient;
    if (!tr.active) {
      return {
        powerPct: state.powerPct,
        pressureMPa: state.pressureMPa,
        flowPct: state.flowPct,
        tInC: state.tInC,
        fz: state.fz,
        hotChannel: state.hotChannel,
      };
    }
    return {
      powerPct: Math.max(tr.basePowerPct * tr.surfFluxFrac, 0.5),
      pressureMPa: state.pressureMPa,
      flowPct: Math.max(tr.baseFlowPct * tr.flowFrac, 3.0),
      tInC: state.tInC,
      fz: state.fz,
      hotChannel: state.hotChannel,
    };
  }

  function recomputeCore() {
    const p = effectiveParams();
    state.core = solveCoreState(p);
    updateTelemetryUI();
  }

  function setRingArc(arcEl, frac, color) {
    const circ = 163.36;
    const clamped = Math.min(Math.max(frac, 0.02), 1.0);
    arcEl.style.strokeDashoffset = (circ * (1.0 - clamped)).toFixed(2);
    arcEl.style.stroke = color;
  }

  function updateTelemetryUI() {
    const c = state.core;
    const tr = state.transient;
    const dict = I18N[state.lang];
    const pal = getPalette();

    const effPct = c.maxTco + tr.cladDnbBoost;

    // 1. MDNBR Gauge
    const mdnbrStr = c.mdnbr > 99 ? ">99" : c.mdnbr.toFixed(3);
    els.valMdnbr.textContent = mdnbrStr;
    els.ringTxtMdnbr.textContent = c.mdnbr > 99 ? "99+" : c.mdnbr.toFixed(2);
    els.subMdnbr.textContent = state.lang === "zh"
      ? `z = ${c.mdnbrZ.toFixed(2)} m (${(c.mdnbrRel * 100).toFixed(0)}% H) · 限值 ≥ 1.30`
      : `z = ${c.mdnbrZ.toFixed(2)} m (${(c.mdnbrRel * 100).toFixed(0)}% H) · Limit ≥ 1.30`;
    let mdClass = "state-ok", mdColor = pal.pine, mdBadge = dict.statusNominal;
    if (c.mdnbr < 1.3) {
      mdClass = "state-danger"; mdColor = pal.crimson; mdBadge = dict.statusBreach;
    } else if (c.mdnbr < 1.6) {
      mdClass = "state-warn"; mdColor = pal.ochre; mdBadge = dict.statusCaution;
    }
    els.cardMdnbr.className = `gauge-card ${mdClass}`;
    els.badgeMdnbr.textContent = mdBadge;
    setRingArc(els.arcMdnbr, Math.min(c.mdnbr / 3.2, 1.0), mdColor);

    // 2. Peak Fuel Centerline Gauge
    els.valFuel.textContent = `${c.maxTcl.toFixed(0)} °C`;
    const fuelPct = Math.min(c.maxTcl / 2800.0, 1.0);
    els.ringTxtFuel.textContent = `${Math.round(fuelPct * 100)}%`;
    els.subFuel.textContent = state.lang === "zh"
      ? `熔化裕量 ${Math.max(2800 - c.maxTcl, 0).toFixed(0)} °C · q'_max ${(c.maxQPrime / 1000).toFixed(1)} kW/m`
      : `Margin ${Math.max(2800 - c.maxTcl, 0).toFixed(0)} °C · q'_max ${(c.maxQPrime / 1000).toFixed(1)} kW/m`;
    const fuelClass = c.maxTcl >= 2800 ? "state-danger" : c.maxTcl >= 2350 ? "state-warn" : "state-accent";
    els.cardFuel.className = `gauge-card ${fuelClass}`;
    setRingArc(els.arcFuel, fuelPct, c.maxTcl >= 2800 ? pal.crimson : c.maxTcl >= 2350 ? pal.ochre : pal.terracotta);

    // 3. Peak Clad Temp (PCT) Gauge
    els.valClad.textContent = `${effPct.toFixed(1)} °C`;
    const pctFrac = Math.min(effPct / 1204.0, 1.0);
    els.ringTxtClad.textContent = `${Math.round(pctFrac * 100)}%`;
    const hasBoil = c.onbZ !== null;
    const cladBadge = tr.cladDnbBoost > 25 ? dict.badgeFilmBoil : hasBoil ? dict.badgeSnb : dict.badgeSinglePhase;
    const cladClass = effPct > 1204 ? "state-danger" : tr.cladDnbBoost > 25 ? "state-warn" : "state-accent";
    els.cardClad.className = `gauge-card ${cladClass}`;
    els.badgeClad.textContent = cladBadge;
    els.subClad.textContent = tr.cladDnbBoost > 25
      ? (state.lang === "zh"
        ? `DNB 后膜态沸腾 (+${tr.cladDnbBoost.toFixed(0)} °C)`
        : `Post-DNB Film Boiling (+${tr.cladDnbBoost.toFixed(0)} °C)`)
      : (state.lang === "zh"
        ? `10 CFR 50.46 < 1204 °C · ${hasBoil ? `沸腾起始 z=${c.onbZ.toFixed(2)} m` : "单相强迫对流"}`
        : `10 CFR 50.46 < 1204 °C · ${hasBoil ? `ONB z=${c.onbZ.toFixed(2)} m` : "Single-Phase"}`);
    setRingArc(els.arcClad, pctFrac, effPct > 1204 ? pal.crimson : tr.cladDnbBoost > 25 ? pal.ochre : pal.prussian);

    // 4. Outlet Subcooling Gauge
    els.valSubcool.textContent = c.outletSubcool > 0.05
      ? `${c.outletSubcool.toFixed(1)} °C`
      : `${dict.satPrefix} (x=${(c.outletXe * 100).toFixed(1)}%)`;
    els.ringTxtSubcool.textContent = `${c.tSat.toFixed(0)}°`;
    els.badgeSubcool.textContent = `${state.pressureMPa.toFixed(1)} MPa`;
    els.subSubcool.textContent = state.lang === "zh"
      ? `出口 ${c.outletTemp.toFixed(1)} °C · 饱和 ${c.tSat.toFixed(1)} °C`
      : `T_out ${c.outletTemp.toFixed(1)} °C · T_sat ${c.tSat.toFixed(1)} °C`;
    const subClass = c.outletXe > 0.05 ? "state-warn" : "state-ok";
    els.cardSubcool.className = `gauge-card ${subClass}`;
    setRingArc(els.arcSubcool, Math.min(Math.max(c.outletSubcool / 40.0, 0.08), 1.0), c.outletXe > 0.05 ? pal.ochre : pal.prussian);

    // Global header status pill
    const pill = els.globalStatusPill;
    pill.className = "status-pill";
    if (c.mdnbr < 1.3 || effPct > 1204 || c.maxTcl >= 2800) {
      pill.classList.add("breach");
      pill.textContent = dict.statusBreach;
    } else if (tr.scramTriggered) {
      pill.classList.add("scram");
      pill.textContent = dict.statusScram;
    } else if (tr.lofaTriggered) {
      pill.classList.add("caution");
      pill.textContent = dict.statusLofa;
    } else if (c.mdnbr < 1.6) {
      pill.classList.add("caution");
      pill.textContent = dict.statusCaution;
    } else {
      pill.textContent = dict.statusNominal;
    }

    // Slider numeric labels
    els.outPower.textContent = `${state.powerPct}% (${Math.round(BASE_CORE.thermalPowerMW * state.powerPct / 100)} MW)`;
    els.outPressure.textContent = `${state.pressureMPa.toFixed(1)} MPa`;
    els.outFlow.textContent = `${state.flowPct}% (${Math.round(c.G)} kg/m²s)`;
    els.outTin.textContent = `${state.tInC.toFixed(1)} °C`;
    els.outFz.textContent = state.fz.toFixed(2);
    els.metaPowerMw.textContent = `${Math.round(c.powerMW)} MWth`;

    // Transient telemetry boxes
    els.transientClock.textContent = `t = ${tr.tSim.toFixed(1)} s`;
    els.telFlow.textContent = `${(tr.active ? tr.flowFrac * tr.baseFlowPct : state.flowPct).toFixed(1)}%`;
    els.telNuc.textContent = `${(tr.active ? tr.nucPowerFrac * tr.basePowerPct : state.powerPct).toFixed(1)}%`;
    els.telFlux.textContent = `${(tr.active ? tr.surfFluxFrac * tr.basePowerPct : state.powerPct).toFixed(1)}%`;

    // Radial pin footer values at active elevation (hover or peak)
    const idx = state.hoverZIndex !== null ? state.hoverZIndex : c.idxPeak;
    els.pinElevLabel.textContent = state.hoverZIndex !== null
      ? `z = ${c.z[idx].toFixed(2)} m (${dict.elevCursor})`
      : `z = ${c.z[idx].toFixed(2)} m (${dict.elevPeak})`;
    els.pTcl.textContent = `${c.tCl[idx].toFixed(0)} °C`;
    els.pTfs.textContent = `${c.tFs[idx].toFixed(0)} °C`;
    els.pTco.textContent = `${(c.tCo[idx] + tr.cladDnbBoost).toFixed(1)} °C`;
    els.pTb.textContent = `${c.tBulk[idx].toFixed(1)} °C`;
  }

  // =========================================================================
  // 6. CANVAS 1: RADIAL FUEL PIN THERMAL CROSS-SECTION
  // =========================================================================

  function thermalRgb(tempC) {
    // Archival ceramic thermal map (350 C -> 2600 C: sienna -> terracotta -> ochre -> warm ivory)
    const t = Math.min(Math.max((tempC - 350) / 2250, 0), 1);
    if (t < 0.38) {
      const f = t / 0.38;
      return [
        Math.round(132 + 48 * f),
        Math.round(52 + 24 * f),
        Math.round(28 + 6 * f),
      ];
    }
    if (t < 0.74) {
      const f = (t - 0.38) / 0.36;
      return [
        Math.round(180 + 42 * f),
        Math.round(76 + 70 * f),
        Math.round(34 + 34 * f),
      ];
    }
    const f = (t - 0.74) / 0.26;
    return [
      Math.round(222 + 26 * f),
      Math.round(146 + 78 * f),
      Math.round(68 + 114 * f),
    ];
  }

  function thermalColor(tempC) {
    const [r, g, b] = thermalRgb(tempC);
    return `rgb(${r}, ${g}, ${b})`;
  }

  function renderPinCanvas(dtSec) {
    const { ctx, w, h } = setupCanvas(els.canvasPin);
    const pal = getPalette();
    const c = state.core;
    const tr = state.transient;
    const idx = state.hoverZIndex !== null ? state.hoverZIndex : c.idxPeak;

    const tCl = c.tCl[idx];
    const tFs = c.tFs[idx];
    const tCi = c.tCi[idx];
    const tCo = c.tCo[idx] + tr.cladDnbBoost;
    const isBoiling = c.boilFlag[idx] >= 1;
    const isFilmBoil = c.dnbr[idx] < 1.0 || tr.cladDnbBoost > 25;
    const flowNorm = Math.min(Math.max(c.G / 3604.0, 0.05), 1.4);

    // Archival paper canvas backing
    ctx.fillStyle = pal.panel;
    ctx.fillRect(0, 0, w, h);

    const cx = w * 0.5;
    const topBand = 26;
    const botBand = 24;
    const cy = topBand + (h - topBand - botBand) * 0.5;
    const cellHalf = Math.max(Math.min((w - 28) * 0.5, (h - topBand - botBand - 8) * 0.5), 54);
    const rCoPx = cellHalf * 0.74;
    const rCiPx = rCoPx * (BASE_CORE.rCi / BASE_CORE.rCo);
    const rFuelPx = rCoPx * (BASE_CORE.rFuel / BASE_CORE.rCo) - 2.2; // renders 85 um He gap visibly

    // 1. Square Lattice Subchannel Unit Cell (p = 12.6 mm)
    ctx.save();
    drawRoundedRect(ctx, cx - cellHalf, cy - cellHalf, cellHalf * 2, cellHalf * 2, 6);
    ctx.fillStyle = pal.waterFill;
    ctx.fill();
    ctx.strokeStyle = pal.prussian;
    ctx.lineWidth = 1.1;
    ctx.setLineDash([4, 3]);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.clip();

    // Subtle subcooled flow tracers in subchannel corners
    for (const p of state.particles) {
      p.phase = (p.phase + dtSec * flowNorm * p.speed * 0.75) % 1.0;
      const dist = rCoPx + 6 + p.rFrac * (cellHalf * 1.26 - rCoPx);
      const px = cx + Math.cos(p.angle) * dist;
      const py = cy + Math.sin(p.angle) * dist;
      const alpha = Math.sin(p.phase * Math.PI) * 0.42;
      ctx.beginPath();
      ctx.arc(px, py, 1.3 + 1.0 * flowNorm, 0, Math.PI * 2);
      ctx.fillStyle = state.theme === "light"
        ? `rgba(18, 59, 93, ${alpha.toFixed(2)})`
        : `rgba(125, 166, 214, ${alpha.toFixed(2)})`;
      ctx.fill();
    }

    // Nucleate boiling micro-bubbles OR steady DNB vapor film annulus
    if (isFilmBoil) {
      ctx.beginPath();
      ctx.arc(cx, cy, rCoPx + 5.5, 0, Math.PI * 2);
      ctx.strokeStyle = state.theme === "light" ? "rgba(185, 28, 28, 0.24)" : "rgba(220, 107, 107, 0.30)";
      ctx.lineWidth = 7;
      ctx.stroke();
      ctx.beginPath();
      ctx.arc(cx, cy, rCoPx + 9, 0, Math.PI * 2);
      ctx.strokeStyle = pal.crimson;
      ctx.lineWidth = 1.2;
      ctx.setLineDash([3, 3]);
      ctx.stroke();
      ctx.setLineDash([]);
    } else if (isBoiling) {
      for (const b of state.bubbles) {
        b.life = (b.life + dtSec * (0.65 + flowNorm * 0.45)) % 1.0;
        const rad = rCoPx + 2.5 + b.life * (cellHalf * 0.32);
        const ang = b.angle + b.drift * b.life;
        const bx = cx + Math.cos(ang) * rad;
        const by = cy + Math.sin(ang) * rad;
        const alpha = (1.0 - b.life) * 0.72;
        ctx.beginPath();
        ctx.arc(bx, by, b.size * (0.45 + 0.65 * b.life), 0, Math.PI * 2);
        ctx.strokeStyle = state.theme === "light"
          ? `rgba(18, 59, 93, ${alpha.toFixed(2)})`
          : `rgba(185, 210, 238, ${alpha.toFixed(2)})`;
        ctx.fillStyle = state.theme === "light"
          ? `rgba(255, 255, 255, ${(alpha * 0.85).toFixed(2)})`
          : `rgba(125, 166, 214, ${(alpha * 0.28).toFixed(2)})`;
        ctx.lineWidth = 1.0;
        ctx.fill();
        ctx.stroke();
      }
    }
    ctx.restore();

    // 2. Zircaloy-4 Metallic Cladding Ring
    const cladFill = isFilmBoil ? pal.crimson : tCo > 365 ? pal.terracotta : pal.steel;
    ctx.beginPath();
    ctx.arc(cx, cy, rCoPx, 0, Math.PI * 2);
    ctx.fillStyle = cladFill;
    ctx.fill();
    ctx.strokeStyle = pal.axis;
    ctx.lineWidth = 1.1;
    ctx.stroke();

    // 3. Helium Gas Gap Ring
    ctx.beginPath();
    ctx.arc(cx, cy, rCiPx, 0, Math.PI * 2);
    ctx.fillStyle = pal.gapFill;
    ctx.fill();
    ctx.strokeStyle = pal.border;
    ctx.lineWidth = 0.9;
    ctx.stroke();

    // 4. UO2 Ceramic Pellet Radial Thermal Field
    const grad = ctx.createRadialGradient(cx, cy, 2, cx, cy, rFuelPx);
    grad.addColorStop(0.0, thermalColor(tCl));
    grad.addColorStop(0.45, thermalColor(tFs + 0.78 * (tCl - tFs)));
    grad.addColorStop(0.82, thermalColor(tFs + 0.33 * (tCl - tFs)));
    grad.addColorStop(1.0, thermalColor(tFs));

    ctx.beginPath();
    ctx.arc(cx, cy, rFuelPx, 0, Math.PI * 2);
    ctx.fillStyle = grad;
    ctx.fill();
    ctx.strokeStyle = "rgba(22, 24, 29, 0.28)";
    ctx.lineWidth = 0.9;
    ctx.stroke();

    // Subtle sintered ceramic radial cracks
    ctx.save();
    ctx.strokeStyle = "rgba(22, 24, 29, 0.14)";
    ctx.lineWidth = 0.75;
    for (let k = 0; k < 5; k++) {
      const a = k * 1.26 + 0.3;
      ctx.beginPath();
      ctx.moveTo(cx + Math.cos(a) * rFuelPx * 0.48, cy + Math.sin(a) * rFuelPx * 0.48);
      ctx.lineTo(cx + Math.cos(a) * rFuelPx * 0.98, cy + Math.sin(a) * rFuelPx * 0.98);
      ctx.stroke();
    }
    ctx.restore();

    // Centerline Temperature Readout (auto-contrast against core luminance)
    const dict = I18N[state.lang];
    const [cr, cg, cb] = thermalRgb(tCl);
    const luma = 0.299 * cr + 0.587 * cg + 0.114 * cb;
    ctx.fillStyle = luma > 152 ? "#16181D" : "#FFFFFF";
    ctx.font = "700 13px 'JetBrains Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(`${tCl.toFixed(0)} °C`, cx, cy - 6);
    ctx.font = "500 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.fillText(dict.pinCoreCenter, cx, cy + 9);

    // Top Header Row (strictly above unit cell)
    const regTxt = isFilmBoil
      ? dict.regFilmBoil
      : isBoiling
      ? dict.regSnb
      : dict.regSinglePhase;
    const regCol = isFilmBoil ? pal.crimson : isBoiling ? pal.terracotta : pal.prussian;
    ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textBaseline = "alphabetic";
    ctx.textAlign = "left";
    ctx.fillStyle = regCol;
    ctx.fillText(regTxt, 10, 15);

    ctx.textAlign = "right";
    ctx.fillStyle = pal.muted;
    ctx.font = "600 9.5px 'JetBrains Mono', monospace";
    ctx.fillText(`v = ${(c.G / 705).toFixed(1)} m/s`, w - 10, 15);

    // Bottom Summary Row (strictly below unit cell)
    ctx.textAlign = "center";
    ctx.fillStyle = pal.textSec;
    ctx.font = "500 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    const dtStr = state.lang === "zh"
      ? `芯块 ΔT ${(tCl - tFs).toFixed(0)}° · 气隙 ΔT ${(tFs - tCi).toFixed(0)}° · 包壳 ΔT ${(tCi - tCo + tr.cladDnbBoost).toFixed(0)}°`
      : `ΔT_UO2 ${(tCl - tFs).toFixed(0)}° · ΔT_gap ${(tFs - tCi).toFixed(0)}° · ΔT_clad ${(tCi - tCo + tr.cladDnbBoost).toFixed(0)}°`;
    ctx.fillText(dtStr, cx, h - 8);
  }

  // =========================================================================
  // 7. CANVAS 2: AXIAL TEMPERATURE PROFILES WITH INTERACTIVE CROSSHAIR
  // =========================================================================

  const axialBounds = { x0: 54, y0: 32, x1: 0, y1: 0 };

  function renderAxialCanvas() {
    const { ctx, w, h } = setupCanvas(els.canvasAxial);
    const pal = getPalette();
    const c = state.core;
    const tr = state.transient;

    const padL = 54, padR = 16, padT = 32, padB = 36;
    const pw = w - padL - padR;
    const ph = h - padT - padB;
    axialBounds.x0 = padL;
    axialBounds.y0 = padT;
    axialBounds.x1 = padL + pw;
    axialBounds.y1 = padT + ph;

    ctx.fillStyle = pal.panel;
    ctx.fillRect(0, 0, w, h);

    const yMin = 240;
    const yMax = Math.max(2200, Math.ceil((c.maxTcl + 200) / 300) * 300);
    const sx = (zv) => padL + (zv / BASE_CORE.H) * pw;
    const sy = (tv) => padT + ph - ((tv - yMin) / (yMax - yMin)) * ph;

    // Dedicated Top Legend Strip (strictly above plot frame -> zero curve overlap)
    const dict = I18N[state.lang];
    ctx.textBaseline = "middle";
    ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.fillStyle = pal.muted;
    ctx.textAlign = "right";
    ctx.fillText(dict.axYLabel, padL - 7, 14);

    const legItems = [
      [dict.axLegTcl, pal.terracotta, false],
      [dict.axLegTfs, pal.ochre, false],
      [dict.axLegTci, pal.violet, false],
      [dict.axLegTco, pal.crimson, false],
      [dict.axLegTb, pal.prussian, false],
      [`${dict.axLegTsat} ${c.tSat.toFixed(0)}°`, pal.prussian, true],
    ];
    let lx = padL;
    ctx.textAlign = "left";
    for (const [lbl, col, isDash] of legItems) {
      const tw = ctx.measureText(lbl).width;
      if (lx + 16 + tw > w - padR + 4) break;
      ctx.strokeStyle = col;
      ctx.lineWidth = isDash ? 1.5 : 2.2;
      ctx.setLineDash(isDash ? [4, 2] : []);
      ctx.beginPath();
      ctx.moveTo(lx, 14);
      ctx.lineTo(lx + 11, 14);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = pal.textSec;
      ctx.fillText(lbl, lx + 14, 14);
      lx += 14 + tw + 11;
    }

    // Gridlines & Ticks
    ctx.textBaseline = "alphabetic";
    ctx.strokeStyle = pal.grid;
    ctx.lineWidth = 1;
    for (let zt = 0; zt <= 3.66 + 0.01; zt += 0.61) {
      const px = sx(zt);
      if (px > padL + 1 && px < padL + pw - 1) {
        ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + ph); ctx.stroke();
      }
      ctx.fillStyle = pal.muted;
      ctx.font = "10px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      ctx.fillText(zt.toFixed(1), px, padT + ph + 14);
    }
    const yStep = yMax > 2600 ? 600 : 400;
    for (let yt = 400; yt <= yMax; yt += yStep) {
      const py = sy(yt);
      if (py > padT + 1 && py < padT + ph - 1) {
        ctx.beginPath(); ctx.moveTo(padL, py); ctx.lineTo(padL + pw, py); ctx.stroke();
      }
      ctx.fillStyle = pal.muted;
      ctx.font = "10px 'JetBrains Mono', monospace";
      ctx.textAlign = "right";
      ctx.fillText(`${yt}`, padL - 7, py + 3.5);
    }

    // ONB shaded region
    if (c.onbZ !== null) {
      const xOnb = sx(c.onbZ);
      ctx.fillStyle = pal.boilFill;
      ctx.fillRect(xOnb, padT, padL + pw - xOnb, ph);
      ctx.strokeStyle = pal.crimson;
      ctx.lineWidth = 1.1;
      ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(xOnb, padT); ctx.lineTo(xOnb, padT + ph); ctx.stroke();
      ctx.setLineDash([]);

      const onbLbl = `${dict.axOnbPrefix} ${c.onbZ.toFixed(2)} m`;
      ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
      const lblW = ctx.measureText(onbLbl).width + 10;
      const tagX = Math.min(Math.max(xOnb + 5, padL + 4), padL + pw - lblW - 4);
      const tagY = padT + 6;
      ctx.fillStyle = pal.calloutBg;
      ctx.strokeStyle = pal.border;
      ctx.lineWidth = 0.8;
      drawRoundedRect(ctx, tagX, tagY, lblW, 17, 3);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = pal.crimson;
      ctx.textAlign = "left";
      ctx.fillText(onbLbl, tagX + 5, tagY + 11.5);
    }

    // T_sat horizontal dashed reference
    const ySat = sy(c.tSat);
    ctx.strokeStyle = pal.prussian;
    ctx.lineWidth = 1.1;
    ctx.setLineDash([5, 4]);
    ctx.beginPath(); ctx.moveTo(padL, ySat); ctx.lineTo(padL + pw, ySat); ctx.stroke();
    ctx.setLineDash([]);

    // Fuel melt line if within vertical range
    if (yMax >= 2750) {
      const yMelt = sy(2800);
      ctx.strokeStyle = pal.crimson;
      ctx.lineWidth = 1.3;
      ctx.setLineDash([6, 3]);
      ctx.beginPath(); ctx.moveTo(padL, yMelt); ctx.lineTo(padL + pw, yMelt); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = pal.crimson;
      ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
      ctx.textAlign = "right";
      ctx.fillText(dict.axMeltLabel, padL + pw - 6, yMelt - 4);
    }

    // Plot curves (archival monograph palette)
    function drawSeries(arr, color, lw, boost = 0) {
      ctx.beginPath();
      for (let i = 0; i < c.N; i++) {
        const px = sx(c.z[i]);
        const py = sy(Math.min(arr[i] + boost, yMax));
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      }
      ctx.strokeStyle = color;
      ctx.lineWidth = lw;
      ctx.lineJoin = "round";
      ctx.stroke();
    }

    drawSeries(c.tCl, pal.terracotta, 2.4);
    drawSeries(c.tFs, pal.ochre, 1.9);
    drawSeries(c.tCi, pal.violet, 1.6, tr.cladDnbBoost);
    drawSeries(c.tCo, pal.crimson, 1.8, tr.cladDnbBoost);
    drawSeries(c.tBulk, pal.prussian, 2.2);

    // Plot Box & X-axis Label
    ctx.strokeStyle = pal.axis;
    ctx.lineWidth = 1.0;
    ctx.strokeRect(padL, padT, pw, ph);
    ctx.fillStyle = pal.textSec;
    ctx.font = "500 10.5px 'Inter', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(dict.axXLabel, padL + pw * 0.5, h - 6);

    // Hover crosshair
    if (state.hoverZIndex !== null) {
      const idx = state.hoverZIndex;
      const px = sx(c.z[idx]);
      ctx.strokeStyle = pal.axis;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + ph); ctx.stroke();
      ctx.setLineDash([]);

      for (const [val, col] of [
        [c.tCl[idx], pal.terracotta],
        [c.tFs[idx], pal.ochre],
        [c.tCo[idx] + tr.cladDnbBoost, pal.crimson],
        [c.tBulk[idx], pal.prussian],
      ]) {
        ctx.beginPath();
        ctx.arc(px, sy(Math.min(val, yMax)), 3.8, 0, Math.PI * 2);
        ctx.fillStyle = col;
        ctx.fill();
        ctx.strokeStyle = pal.dotStroke;
        ctx.lineWidth = 1.4;
        ctx.stroke();
      }
    }
  }

  // =========================================================================
  // 8. CANVAS 3: W-3 DNBR MARGIN CURVE OR LIVE LOFA TRANSIENT TRACE
  // =========================================================================

  const dnbrBounds = { x0: 54, y0: 32, x1: 0, y1: 0 };

  function renderDnbrCanvas() {
    if (state.dnbrViewMode === "transient") {
      renderTransientTrace();
      return;
    }

    const { ctx, w, h } = setupCanvas(els.canvasDnbr);
    const pal = getPalette();
    const c = state.core;

    const padL = 54, padR = 58, padT = 32, padB = 36;
    const pw = w - padL - padR;
    const ph = h - padT - padB;
    dnbrBounds.x0 = padL; dnbrBounds.y0 = padT;
    dnbrBounds.x1 = padL + pw; dnbrBounds.y1 = padT + ph;

    ctx.fillStyle = pal.panel;
    ctx.fillRect(0, 0, w, h);

    const sx = (zv) => padL + (zv / BASE_CORE.H) * pw;
    const dnbrCap = 7.0;
    const syDnbr = (dv) => padT + ph - (Math.min(dv, dnbrCap) / dnbrCap) * ph;
    const fluxCap = 5.5; // MW/m^2
    const syFlux = (fv) => padT + ph - (Math.min(fv, fluxCap) / fluxCap) * ph;

    // Dedicated Top Header & Legend Strip (above plot box -> zero overlap)
    const dict = I18N[state.lang];
    ctx.textBaseline = "middle";
    ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.fillStyle = pal.pine;
    ctx.textAlign = "right";
    ctx.fillText("DNBR", padL - 7, 14);
    ctx.fillStyle = pal.terracotta;
    ctx.textAlign = "left";
    ctx.fillText("MW/m²", padL + pw + 7, 14);

    const lItems = [
      [dict.dnbrLegDnbr, c.mdnbr < 1.3 ? pal.crimson : pal.pine, false],
      [dict.dnbrLegChf, pal.prussian, true],
      [dict.dnbrLegFlux, pal.terracotta, false],
    ];
    let lx = padL;
    for (const [lbl, col, isDash] of lItems) {
      const tw = ctx.measureText(lbl).width;
      if (lx + 18 + tw > padL + pw) break;
      ctx.strokeStyle = col;
      ctx.lineWidth = isDash ? 1.8 : 2.3;
      ctx.setLineDash(isDash ? [4, 2] : []);
      ctx.beginPath();
      ctx.moveTo(lx, 14);
      ctx.lineTo(lx + 12, 14);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = pal.textSec;
      ctx.textAlign = "left";
      ctx.fillText(lbl, lx + 16, 14);
      lx += 16 + tw + 16;
    }

    // Grid & Ticks
    ctx.textBaseline = "alphabetic";
    ctx.strokeStyle = pal.grid;
    ctx.lineWidth = 1;
    for (let zt = 0; zt <= 3.66 + 0.01; zt += 0.61) {
      const px = sx(zt);
      if (px > padL + 1 && px < padL + pw - 1) {
        ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + ph); ctx.stroke();
      }
      ctx.fillStyle = pal.muted;
      ctx.font = "10px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      ctx.fillText(`${zt.toFixed(1)}`, px, padT + ph + 14);
    }
    for (let dTick = 0; dTick <= 7; dTick += 1) {
      const py = syDnbr(dTick);
      if (py > padT + 1 && py < padT + ph - 1) {
        ctx.beginPath(); ctx.moveTo(padL, py); ctx.lineTo(padL + pw, py); ctx.stroke();
      }
      ctx.fillStyle = pal.pine;
      ctx.font = "10px 'JetBrains Mono', monospace";
      ctx.textAlign = "right";
      ctx.fillText(dTick.toFixed(1), padL - 7, py + 3.5);
    }
    for (let fTick = 0; fTick <= 5; fTick += 1) {
      const py = syFlux(fTick);
      ctx.fillStyle = pal.terracotta;
      ctx.font = "10px 'JetBrains Mono', monospace";
      ctx.textAlign = "left";
      ctx.fillText(`${fTick.toFixed(1)}`, padL + pw + 7, py + 3.5);
    }

    // DNB Design Limit Band (< 1.30)
    const yLim = syDnbr(1.30);
    ctx.fillStyle = pal.dangerFill;
    ctx.fillRect(padL, yLim, pw, padT + ph - yLim);
    ctx.strokeStyle = pal.crimson;
    ctx.lineWidth = 1.5;
    ctx.setLineDash([6, 4]);
    ctx.beginPath(); ctx.moveTo(padL, yLim); ctx.lineTo(padL + pw, yLim); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = pal.crimson;
    ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "left";
    ctx.fillText(dict.dnbrLimitLabel, padL + 8, Math.min(yLim + 14, padT + ph - 5));

    // Midplane reference line (label placed on left side so it never meets upper-core MDNBR box)
    const xMid = sx(1.83);
    ctx.strokeStyle = pal.muted;
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 4]);
    ctx.beginPath(); ctx.moveTo(xMid, padT); ctx.lineTo(xMid, padT + ph); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = pal.muted;
    ctx.font = "500 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "right";
    ctx.fillText(dict.dnbrMidplane, xMid - 6, padT + 13);

    // Curves
    function plotCurve(arr, mapY, col, lw, dash = []) {
      ctx.beginPath();
      let started = false;
      for (let i = 0; i < c.N; i++) {
        const val = arr[i];
        if (!Number.isFinite(val)) continue;
        const px = sx(c.z[i]);
        const py = mapY(val);
        if (!started) { ctx.moveTo(px, py); started = true; }
        else ctx.lineTo(px, py);
      }
      ctx.strokeStyle = col;
      ctx.lineWidth = lw;
      ctx.lineJoin = "round";
      ctx.setLineDash(dash);
      ctx.stroke();
      ctx.setLineDash([]);
    }

    const qChfMW = Array.from(c.qChfNU, (v) => v / 1e6);
    const qLocMW = Array.from(c.qFlux, (v) => v / 1e6);
    plotCurve(qChfMW, syFlux, pal.prussian, 1.8, [5, 3]);
    plotCurve(qLocMW, syFlux, pal.terracotta, 2.0);
    plotCurve(c.dnbr, syDnbr, c.mdnbr < 1.3 ? pal.crimson : pal.pine, 2.6);

    // Highlight MDNBR point + crisp archival callout box
    const mx = sx(c.mdnbrZ);
    const my = syDnbr(c.mdnbr);
    const mCol = c.mdnbr < 1.3 ? pal.crimson : c.mdnbr < 1.6 ? pal.ochre : pal.pine;
    const statusTxt = c.mdnbr < 1.3 ? dict.statusBreach : c.mdnbr < 1.6 ? dict.statusCaution : dict.statusNominal;
    const line1 = `MDNBR = ${c.mdnbr.toFixed(3)} (${statusTxt})`;
    const line2 = state.lang === "zh"
      ? `位置 z=${c.mdnbrZ.toFixed(2)} m (${(c.mdnbrRel * 100).toFixed(0)}%) · Tong F=${c.tongF[c.mdnbrIdx].toFixed(2)}`
      : `z=${c.mdnbrZ.toFixed(2)} m (${(c.mdnbrRel * 100).toFixed(0)}%) · Tong F=${c.tongF[c.mdnbrIdx].toFixed(2)}`;

    ctx.font = "700 10px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    const w1 = ctx.measureText(line1).width;
    ctx.font = "500 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    const w2 = ctx.measureText(line2).width;
    const boxW = Math.max(204, Math.ceil(Math.max(w1, w2)) + 16), boxH = 36;
    const bx = Math.min(Math.max(mx - boxW * 0.45, padL + 8), padL + pw - boxW - 8);
    let by = my - boxH - 16;
    if (by < padT + 8) by = Math.min(my + 16, yLim - boxH - 6);
    by = Math.max(padT + 8, Math.min(by, padT + ph - boxH - 8));

    // Short leader line connecting marker and callout
    const anchorY = by + boxH < my ? by + boxH : by;
    const anchorX = Math.min(Math.max(mx, bx + 10), bx + boxW - 10);
    ctx.strokeStyle = mCol;
    ctx.lineWidth = 1.0;
    ctx.beginPath();
    ctx.moveTo(mx, my);
    ctx.lineTo(anchorX, anchorY);
    ctx.stroke();

    // Marker dot
    ctx.beginPath();
    ctx.arc(mx, my, 5.2, 0, Math.PI * 2);
    ctx.fillStyle = mCol;
    ctx.fill();
    ctx.strokeStyle = pal.dotStroke;
    ctx.lineWidth = 1.8;
    ctx.stroke();

    // Callout frame
    ctx.fillStyle = pal.calloutBg;
    ctx.strokeStyle = mCol;
    ctx.lineWidth = 1.1;
    drawRoundedRect(ctx, bx, by, boxW, boxH, 4);
    ctx.fill();
    ctx.stroke();

    ctx.fillStyle = mCol;
    ctx.font = "700 10px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "left";
    ctx.fillText(line1, bx + 8, by + 14);
    ctx.fillStyle = pal.textSec;
    ctx.font = "500 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.fillText(line2, bx + 8, by + 28);

    // Hover crosshair
    if (state.dnbrHoverIdx !== null) {
      const i = state.dnbrHoverIdx;
      const px = sx(c.z[i]);
      ctx.strokeStyle = pal.axis;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + ph); ctx.stroke();
      ctx.setLineDash([]);
    }

    // Plot Box & X-axis Label
    ctx.strokeStyle = pal.axis;
    ctx.lineWidth = 1.0;
    ctx.strokeRect(padL, padT, pw, ph);
    ctx.fillStyle = pal.textSec;
    ctx.font = "500 10.5px 'Inter', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(dict.axXLabel, padL + pw * 0.5, h - 6);
  }

  function renderTransientTrace() {
    const { ctx, w, h } = setupCanvas(els.canvasDnbr);
    const pal = getPalette();
    const dict = I18N[state.lang];
    const hist = state.transient.history;

    const padL = 54, padR = 54, padT = 32, padB = 36;
    const pw = w - padL - padR;
    const ph = h - padT - padB;

    ctx.fillStyle = pal.panel;
    ctx.fillRect(0, 0, w, h);

    const tMax = Math.max(25, hist.length > 0 ? Math.ceil(hist[hist.length - 1].t / 5) * 5 : 25);
    const sx = (tv) => padL + (tv / tMax) * pw;
    const syPct = (v) => padT + ph - (Math.min(v, 115) / 115) * ph;
    const syDnbr = (v) => padT + ph - (Math.min(v, 6.0) / 6.0) * ph;

    // Top Header & Legend Strip (strictly above plot box)
    ctx.textBaseline = "middle";
    ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.fillStyle = pal.prussian;
    ctx.textAlign = "right";
    ctx.fillText("%", padL - 7, 14);
    ctx.fillStyle = pal.pine;
    ctx.textAlign = "left";
    ctx.fillText("MDNBR", padL + pw + 7, 14);

    let lx = padL;
    for (const [lbl, col, isDash] of [
      [dict.transLegFlow, pal.prussian, false],
      [dict.transLegNuc, pal.ochre, true],
      [dict.transLegFlux, pal.terracotta, false],
      [dict.transLegMdnbr, pal.pine, false],
    ]) {
      const tw = ctx.measureText(lbl).width;
      if (lx + 18 + tw > padL + pw) break;
      ctx.strokeStyle = col;
      ctx.lineWidth = isDash ? 1.7 : 2.3;
      ctx.setLineDash(isDash ? [4, 2] : []);
      ctx.beginPath();
      ctx.moveTo(lx, 14);
      ctx.lineTo(lx + 12, 14);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = pal.textSec;
      ctx.textAlign = "left";
      ctx.fillText(lbl, lx + 16, 14);
      lx += 16 + tw + 14;
    }

    // Grid & Ticks
    ctx.textBaseline = "alphabetic";
    ctx.strokeStyle = pal.grid;
    ctx.lineWidth = 1;
    const tStep = tMax > 60 ? 15 : 5;
    for (let tt = 0; tt <= tMax; tt += tStep) {
      const px = sx(tt);
      if (px > padL + 1 && px < padL + pw - 1) {
        ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + ph); ctx.stroke();
      }
      ctx.fillStyle = pal.muted;
      ctx.font = "10px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      ctx.fillText(`${tt}s`, px, padT + ph + 14);
    }
    for (let pTick = 0; pTick <= 100; pTick += 25) {
      const py = syPct(pTick);
      if (py > padT + 1 && py < padT + ph - 1) {
        ctx.beginPath(); ctx.moveTo(padL, py); ctx.lineTo(padL + pw, py); ctx.stroke();
      }
      ctx.fillStyle = pal.prussian;
      ctx.textAlign = "right";
      ctx.fillText(`${pTick}%`, padL - 7, py + 3.5);
    }
    for (let dTick = 0; dTick <= 6; dTick += 1.5) {
      const py = syDnbr(dTick);
      ctx.fillStyle = pal.pine;
      ctx.textAlign = "left";
      ctx.fillText(dTick.toFixed(1), padL + pw + 7, py + 3.5);
    }

    // MDNBR = 1.30 limit zone
    const yLim = syDnbr(1.3);
    ctx.fillStyle = pal.dangerFill;
    ctx.fillRect(padL, yLim, pw, padT + ph - yLim);
    ctx.strokeStyle = pal.crimson;
    ctx.lineWidth = 1.4;
    ctx.setLineDash([5, 4]);
    ctx.beginPath(); ctx.moveTo(padL, yLim); ctx.lineTo(padL + pw, yLim); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = pal.crimson;
    ctx.font = "600 9.5px 'JetBrains Mono', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "left";
    ctx.fillText(dict.transLimitLabel, padL + 8, Math.min(yLim + 14, padT + ph - 5));

    if (hist.length < 2) {
      ctx.fillStyle = pal.muted;
      ctx.font = "500 12px 'Inter', 'PingFang SC', 'Microsoft YaHei', sans-serif";
      ctx.textAlign = "center";
      ctx.fillText(dict.transEmptyHint, padL + pw * 0.5, padT + ph * 0.46);
    } else {
      const plotH = (getter, mapY, col, lw, dash = []) => {
        ctx.beginPath();
        hist.forEach((pt, idx) => {
          const px = sx(pt.t), py = mapY(getter(pt));
          if (idx === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
        });
        ctx.strokeStyle = col;
        ctx.lineWidth = lw;
        ctx.lineJoin = "round";
        ctx.setLineDash(dash);
        ctx.stroke();
        ctx.setLineDash([]);
      };
      plotH((p) => p.flow, syPct, pal.prussian, 2.2);
      plotH((p) => p.nuc, syPct, pal.ochre, 1.7, [5, 3]);
      plotH((p) => p.flux, syPct, pal.terracotta, 2.2);
      plotH((p) => p.mdnbr, syDnbr, pal.pine, 2.5);
    }

    ctx.strokeStyle = pal.axis;
    ctx.lineWidth = 1.0;
    ctx.strokeRect(padL, padT, pw, ph);
    ctx.fillStyle = pal.textSec;
    ctx.font = "500 10.5px 'Inter', 'PingFang SC', 'Microsoft YaHei', sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(dict.transXLabel, padL + pw * 0.5, h - 6);
  }

  // =========================================================================
  // 9. REAL-TIME ANIMATION & TRANSIENT ODE LOOP
  // =========================================================================

  let lastFrameMs = performance.now();
  let histAccum = 0;

  function stepTransient(dt) {
    const tr = state.transient;
    if (!tr.active) return;

    // Advance simulated clock (1.5x real-time for crisp engaging playback)
    const dtSim = Math.min(dt, 0.05) * 1.5;
    tr.tSim += dtSim;

    // Auto RPS low-flow SCRAM 1.8 s after LOFA if enabled
    if (tr.lofaTriggered && !tr.scramTriggered && els.chkAutoScram.checked) {
      if (tr.tSim - tr.tLofa >= 1.8) {
        tr.scramTriggered = true;
        tr.tScram = tr.tSim;
      }
    }

    // 1. RCP flywheel coastdown
    if (tr.lofaTriggered) {
      const dtL = Math.max(tr.tSim - tr.tLofa, 0);
      tr.flowFrac = BASE_CORE.naturalCircFrac + (1.0 - BASE_CORE.naturalCircFrac) / (1.0 + dtL / BASE_CORE.tauPump);
    } else {
      tr.flowFrac = 1.0;
    }

    // 2. Nuclear fission + ANS-5.1 decay heat
    if (tr.scramTriggered) {
      const ts = Math.max(tr.tSim - tr.tScram, 0);
      const pDecay = ans51Decay(ts);
      const promptDrop = Math.exp(-ts / 0.65);
      const delayedTail = 0.085 * Math.exp(-0.08 * ts) * (1.0 - promptDrop);
      tr.nucPowerFrac = Math.min(1.0, (1.0 - 0.066) * (promptDrop + delayedTail) + pDecay);
    } else {
      tr.nucPowerFrac = 1.0;
    }

    // 3. Fuel-pin thermal inertia ODE: tau_f * dq_surf/dt = P_nuc - q_surf
    const alpha = Math.exp(-dtSim / BASE_CORE.tauFuel);
    tr.surfFluxFrac = tr.nucPowerFrac + (tr.surfFluxFrac - tr.nucPowerFrac) * alpha;

    // Recompute instantaneous subchannel & DNBR
    recomputeCore();

    // 4. Post-DNB film boiling clad overheat excursion if MDNBR < 1.0
    const c = state.core;
    if (c.mdnbr < 1.0) {
      const qPeak = c.qFlux[c.idxPeak];
      const hFilm = 950.0 + 450.0 * tr.flowFrac;
      const targetBoost = Math.max(c.tSat + qPeak / hFilm - c.maxTco, 0);
      const tauClad = (6560 * 330 * BASE_CORE.cladThick) / hFilm;
      tr.cladDnbBoost += (targetBoost - tr.cladDnbBoost) * (1.0 - Math.exp(-dtSim / Math.max(tauClad, 0.5)));
    } else {
      tr.cladDnbBoost *= Math.exp(-dtSim / 1.5);
    }

    // Sample history every 0.25 s sim time
    histAccum += dtSim;
    if (histAccum >= 0.25 || tr.history.length === 0) {
      histAccum = 0;
      tr.history.push({
        t: tr.tSim,
        flow: tr.flowFrac * tr.baseFlowPct,
        nuc: tr.nucPowerFrac * tr.basePowerPct,
        flux: tr.surfFluxFrac * tr.basePowerPct,
        mdnbr: c.mdnbr,
        pct: c.maxTco + tr.cladDnbBoost,
        tfuel: c.maxTcl,
      });
      if (tr.history.length > 480) tr.history.shift();
    }

    updateTelemetryUI();
  }

  function animLoop(nowMs) {
    const dt = Math.min((nowMs - lastFrameMs) / 1000, 0.05);
    lastFrameMs = nowMs;

    if (state.activeTab === "sim") {
      if (state.transient.active) {
        stepTransient(dt);
      }
      renderPinCanvas(dt);
      renderAxialCanvas();
      renderDnbrCanvas();
    }
    requestAnimationFrame(animLoop);
  }

  // =========================================================================
  // 10. CONTROLS, PRESETS & INTERACTIVE CROSSHAIR EVENTS
  // =========================================================================

  function setDnbrMode(mode) {
    state.dnbrViewMode = mode;
    els.btnModeDnbr.classList.toggle("active", mode === "axial");
    els.btnModeTrans.classList.toggle("active", mode === "transient");
    const d = I18N[state.lang];
    els.dnbrPanelTitle.textContent = mode === "axial" ? d.vizDnbrTitle : d.vizTransTitle;
    els.dnbrHud.classList.remove("visible");
  }

  function resetToSteady() {
    state.transient = {
      active: false,
      lofaTriggered: false,
      scramTriggered: false,
      tSim: 0,
      tLofa: null,
      tScram: null,
      flowFrac: 1.0,
      nucPowerFrac: 1.0,
      surfFluxFrac: 1.0,
      cladDnbBoost: 0.0,
      basePowerPct: state.powerPct,
      baseFlowPct: state.flowPct,
      history: [],
    };
    histAccum = 0;
    setDnbrMode("axial");
    recomputeCore();
  }

  function applyPreset(name) {
    const presets = {
      nominal: { powerPct: 100, pressureMPa: 15.5, flowPct: 100, tInC: 291.5, fz: 1.45, hotChannel: true },
      overpower: { powerPct: 125, pressureMPa: 15.5, flowPct: 95, tInC: 294.0, fz: 1.50, hotChannel: true },
      depress: { powerPct: 100, pressureMPa: 12.5, flowPct: 92, tInC: 291.5, fz: 1.45, hotChannel: true },
      peaked: { powerPct: 108, pressureMPa: 15.5, flowPct: 96, tInC: 292.0, fz: 1.68, hotChannel: true },
    };
    const p = presets[name];
    if (!p) return;
    Object.assign(state, p);
    els.slPower.value = p.powerPct;
    els.slPressure.value = p.pressureMPa;
    els.slFlow.value = p.flowPct;
    els.slTin.value = p.tInC;
    els.slFz.value = p.fz;
    els.btnChHot.classList.toggle("active", p.hotChannel);
    els.btnChAvg.classList.toggle("active", !p.hotChannel);
    document.querySelectorAll(".preset-btn").forEach((b) => b.classList.toggle("active", b.dataset.preset === name));
    resetToSteady();
  }

  function bindControlEvents() {
    const onSlider = () => {
      state.powerPct = Number(els.slPower.value);
      state.pressureMPa = Number(els.slPressure.value);
      state.flowPct = Number(els.slFlow.value);
      state.tInC = Number(els.slTin.value);
      state.fz = Number(els.slFz.value);
      document.querySelectorAll(".preset-btn").forEach((b) => b.classList.remove("active"));
      if (state.transient.active) resetToSteady();
      else recomputeCore();
    };
    [els.slPower, els.slPressure, els.slFlow, els.slTin, els.slFz].forEach((el) => el.addEventListener("input", onSlider));

    document.querySelectorAll(".preset-btn").forEach((btn) => {
      btn.addEventListener("click", () => applyPreset(btn.dataset.preset));
    });

    els.btnChHot.addEventListener("click", () => {
      state.hotChannel = true;
      els.btnChHot.classList.add("active");
      els.btnChAvg.classList.remove("active");
      recomputeCore();
    });
    els.btnChAvg.addEventListener("click", () => {
      state.hotChannel = false;
      els.btnChAvg.classList.add("active");
      els.btnChHot.classList.remove("active");
      recomputeCore();
    });

    // Emergency LOFA button
    els.btnTriggerLofa.addEventListener("click", () => {
      const tr = state.transient;
      if (!tr.active) {
        tr.active = true;
        tr.tSim = 0;
        tr.basePowerPct = state.powerPct;
        tr.baseFlowPct = state.flowPct;
        tr.flowFrac = 1.0;
        tr.nucPowerFrac = 1.0;
        tr.surfFluxFrac = 1.0;
        tr.cladDnbBoost = 0.0;
        tr.history = [];
        histAccum = 1;
      }
      if (!tr.lofaTriggered) {
        tr.lofaTriggered = true;
        tr.tLofa = tr.tSim;
      }
      setDnbrMode("transient");
    });

    // Emergency SCRAM button
    els.btnScram.addEventListener("click", () => {
      const tr = state.transient;
      if (!tr.active) {
        tr.active = true;
        tr.tSim = 0;
        tr.basePowerPct = state.powerPct;
        tr.baseFlowPct = state.flowPct;
        tr.flowFrac = 1.0;
        tr.nucPowerFrac = 1.0;
        tr.surfFluxFrac = 1.0;
        tr.cladDnbBoost = 0.0;
        tr.history = [];
        histAccum = 1;
      }
      if (!tr.scramTriggered) {
        tr.scramTriggered = true;
        tr.tScram = tr.tSim;
      }
      setDnbrMode("transient");
    });

    els.btnReset.addEventListener("click", () => applyPreset("nominal"));
    els.btnModeDnbr.addEventListener("click", () => setDnbrMode("axial"));
    els.btnModeTrans.addEventListener("click", () => setDnbrMode("transient"));

    // Interactive Crosshair on Axial Canvas (live-syncs Radial Pin Cutaway!)
    els.canvasAxial.addEventListener("mousemove", (e) => {
      const rect = els.canvasAxial.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      if (mx < axialBounds.x0 || mx > axialBounds.x1) {
        state.hoverZIndex = null;
        els.axialHud.classList.remove("visible");
        updateTelemetryUI();
        return;
      }
      const frac = (mx - axialBounds.x0) / (axialBounds.x1 - axialBounds.x0);
      const idx = Math.min(Math.max(Math.round(frac * (state.core.N - 1)), 0), state.core.N - 1);
      state.hoverZIndex = idx;
      const c = state.core;
      const boost = state.transient.cladDnbBoost;
      els.axialHud.innerHTML = state.lang === "zh"
        ? `<strong>高度 z = ${c.z[idx].toFixed(2)} m</strong>（${(c.z[idx] / BASE_CORE.H * 100).toFixed(0)}%）<br>` +
          `线功率 q' = ${(c.qPrime[idx] / 1000).toFixed(1)} kW/m · 含汽率 x_e = ${c.xEq[idx].toFixed(3)}<br>` +
          `中心 T_cl = ${c.tCl[idx].toFixed(0)} °C · 芯表 T_fs = ${c.tFs[idx].toFixed(0)} °C<br>` +
          `外壁 T_co = ${(c.tCo[idx] + boost).toFixed(1)} °C · 主流 T_b = ${c.tBulk[idx].toFixed(1)} °C`
        : `<strong>z = ${c.z[idx].toFixed(2)} m</strong> (${(c.z[idx] / BASE_CORE.H * 100).toFixed(0)}%)<br>` +
          `q' = ${(c.qPrime[idx] / 1000).toFixed(1)} kW/m · x_e = ${c.xEq[idx].toFixed(3)}<br>` +
          `T_cl = ${c.tCl[idx].toFixed(0)} °C · T_fs = ${c.tFs[idx].toFixed(0)} °C<br>` +
          `T_co = ${(c.tCo[idx] + boost).toFixed(1)} °C · T_b = ${c.tBulk[idx].toFixed(1)} °C`;
      els.axialHud.classList.add("visible");
      updateTelemetryUI();
    });
    els.canvasAxial.addEventListener("mouseleave", () => {
      state.hoverZIndex = null;
      els.axialHud.classList.remove("visible");
      updateTelemetryUI();
    });

    // Interactive Crosshair on DNBR Canvas
    els.canvasDnbr.addEventListener("mousemove", (e) => {
      if (state.dnbrViewMode !== "axial") return;
      const rect = els.canvasDnbr.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      if (mx < dnbrBounds.x0 || mx > dnbrBounds.x1) {
        state.dnbrHoverIdx = null;
        els.dnbrHud.classList.remove("visible");
        return;
      }
      const frac = (mx - dnbrBounds.x0) / (dnbrBounds.x1 - dnbrBounds.x0);
      const idx = Math.min(Math.max(Math.round(frac * (state.core.N - 1)), 0), state.core.N - 1);
      state.dnbrHoverIdx = idx;
      const c = state.core;
      els.dnbrHud.innerHTML = state.lang === "zh"
        ? `<strong>高度 z = ${c.z[idx].toFixed(2)} m</strong> · DNBR = <strong>${c.dnbr[idx].toFixed(2)}</strong><br>` +
          `局部热流 q''(z) = ${(c.qFlux[idx] / 1e6).toFixed(3)} MW/m²<br>` +
          `临界热流 q''_CHF,NU = ${(c.qChfNU[idx] / 1e6).toFixed(3)} MW/m² (Tong F = ${c.tongF[idx].toFixed(3)})`
        : `<strong>z = ${c.z[idx].toFixed(2)} m</strong> · DNBR = <strong>${c.dnbr[idx].toFixed(2)}</strong><br>` +
          `q''(z) = ${(c.qFlux[idx] / 1e6).toFixed(3)} MW/m²<br>` +
          `q''_CHF,NU = ${(c.qChfNU[idx] / 1e6).toFixed(3)} MW/m² (Tong F = ${c.tongF[idx].toFixed(3)})`;
      els.dnbrHud.classList.add("visible");
    });
    els.canvasDnbr.addEventListener("mouseleave", () => {
      state.dnbrHoverIdx = null;
      els.dnbrHud.classList.remove("visible");
    });
  }

  // =========================================================================
  // 11. TAB 2: 8-CHAPTER OFFLINE KATEX + MARKED READER
  // =========================================================================

  function renderMarkdownWithProtectedMath(mdText) {
    // Shield $$...$$ and $...$ before Marked parses Markdown (prevents _ italic corruption)
    const mathTokens = [];
    const shield = (match) => {
      const id = `@@MATH_TOKEN_${mathTokens.length}@@`;
      mathTokens.push(match);
      return id;
    };
    let protectedMd = mdText.replace(/\$\$[\s\S]+?\$\$/g, shield);
    protectedMd = protectedMd.replace(/(?<!\$)\$(?!\$)([^\n$]+?)\$(?!\$)/g, shield);

    let html = window.marked ? window.marked.parse(protectedMd) : `<pre>${mdText}</pre>`;
    html = html.replace(/@@MATH_TOKEN_(\d+)@@/g, (_, idx) => mathTokens[Number(idx)]);
    return html;
  }

  function renderChapterList() {
    const notes = window.PWR_NOTES_DATA || [];
    const dict = I18N[state.lang];
    const q = state.searchQuery.trim().toLowerCase();
    els.chapterList.innerHTML = "";

    const filtered = notes
      .map((ch, idx) => ({ ch, idx }))
      .filter(({ ch }) => {
        if (!q) return true;
        return (
          ch.enTitle.toLowerCase().includes(q) ||
          ch.zhTitle.toLowerCase().includes(q) ||
          ch.enTag.toLowerCase().includes(q) ||
          ch.zhTag.toLowerCase().includes(q) ||
          (ch.markdown || "").toLowerCase().includes(q) ||
          (ch.markdownZh || "").toLowerCase().includes(q)
        );
      });

    if (filtered.length === 0) {
      els.chapterList.innerHTML = `<div style="padding:14px;color:var(--text-muted);font-size:12px;">${dict.noMatchingCh}</div>`;
      return;
    }

    for (const { ch, idx } of filtered) {
      const btn = document.createElement("button");
      btn.className = `chapter-item${idx === state.chapterIdx ? " active" : ""}`;
      const title = state.lang === "zh" ? ch.zhTitle : ch.enTitle;
      const tag = state.lang === "zh" ? ch.zhTag : ch.enTag;
      const chBadge = state.lang === "zh" ? `第 ${ch.num} 章` : `CH ${ch.num}`;
      const minBadge = state.lang === "zh" ? `${ch.readMin} 分钟` : `${ch.readMin} min`;
      btn.innerHTML = `
        <div class="ch-top"><span>${chBadge}</span><span>${minBadge}</span></div>
        <div class="ch-title">${title}</div>
        <div class="ch-tag">${tag}</div>
      `;
      btn.addEventListener("click", () => openChapter(idx));
      els.chapterList.appendChild(btn);
    }
  }

  function openChapter(idx, shouldScroll = true) {
    const notes = window.PWR_NOTES_DATA || [];
    if (!notes[idx]) return;
    state.chapterIdx = idx;
    const ch = notes[idx];
    const totalStr = String(notes.length).padStart(2, "0");

    els.readerBreadcrumb.textContent = state.lang === "zh"
      ? `第 ${ch.num} / ${totalStr} 章 · ${ch.zhTag}`
      : `Chapter ${ch.num} / ${totalStr} · ${ch.enTag}`;
    els.readerReadTime.textContent = state.lang === "zh"
      ? `约 ${ch.readMin} 分钟 · 离线 KaTeX 渲染`
      : `~${ch.readMin} min · Offline KaTeX`;

    const mdSource = state.lang === "zh" && ch.markdownZh ? ch.markdownZh : ch.markdown;
    els.readerBody.innerHTML = renderMarkdownWithProtectedMath(mdSource);

    // Render KaTeX math offline
    if (typeof window.renderMathInElement === "function") {
      window.renderMathInElement(els.readerBody, {
        delimiters: [
          { left: "$$", right: "$$", display: true },
          { left: "$", right: "$", display: false },
        ],
        throwOnError: false,
        strict: false,
      });
    }

    // Bind figure click-to-zoom lightbox
    els.readerBody.querySelectorAll("img").forEach((img) => {
      img.addEventListener("click", () => {
        els.lightboxImg.src = img.src;
        els.lightbox.classList.add("open");
      });
    });

    els.btnPrevCh.disabled = idx === 0;
    els.btnNextCh.disabled = idx === notes.length - 1;
    renderChapterList();
    if (shouldScroll) {
      window.scrollTo({ top: 0, behavior: "smooth" });
    }
  }

  // =========================================================================
  // 12. NAVIGATION, THEME & BILINGUAL SWITCHING
  // =========================================================================

  function applyLanguage(rerenderReader = true) {
    const dict = I18N[state.lang];
    try { localStorage.setItem("pwr_lang", state.lang); } catch {}
    document.documentElement.lang = state.lang === "zh" ? "zh-CN" : "en";
    document.title = dict.pageTitle;

    document.querySelectorAll("[data-i18n]").forEach((el) => {
      const key = el.getAttribute("data-i18n");
      if (dict[key]) el.textContent = dict[key];
    });
    document.querySelectorAll("[data-i18n-placeholder]").forEach((el) => {
      const key = el.getAttribute("data-i18n-placeholder");
      if (dict[key]) el.placeholder = dict[key];
    });
    document.querySelectorAll("[data-i18n-title]").forEach((el) => {
      const key = el.getAttribute("data-i18n-title");
      if (dict[key]) el.title = dict[key];
    });

    els.themeToggle.textContent = state.theme === "dark" ? dict.themeLight : dict.themeDark;
    els.dnbrPanelTitle.textContent = state.dnbrViewMode === "axial" ? dict.vizDnbrTitle : dict.vizTransTitle;
    els.lightboxImg.alt = dict.lightboxAlt;

    const portalUrl = `https://zephyr-zzf27.github.io/?lang=${state.lang}`;
    if (els.portalBackLink) els.portalBackLink.href = portalUrl;
    if (els.footerPortalLink) els.footerPortalLink.href = portalUrl;

    updateTelemetryUI();
    if (rerenderReader) {
      openChapter(state.chapterIdx, false);
    } else {
      renderChapterList();
    }
  }

  function switchTab(tab) {
    state.activeTab = tab;
    const isSim = tab === "sim";
    els.tabBtnSim.classList.toggle("active", isSim);
    els.tabBtnReader.classList.toggle("active", !isSim);
    els.tabBtnSim.setAttribute("aria-selected", String(isSim));
    els.tabBtnReader.setAttribute("aria-selected", String(!isSim));
    els.viewSim.classList.toggle("active", isSim);
    els.viewReader.classList.toggle("active", !isSim);
  }

  function init() {
    document.documentElement.setAttribute("data-theme", state.theme);

    els.tabBtnSim.addEventListener("click", () => switchTab("sim"));
    els.tabBtnReader.addEventListener("click", () => switchTab("reader"));

    els.langToggle.addEventListener("click", () => {
      state.lang = state.lang === "en" ? "zh" : "en";
      applyLanguage(true);
    });

    els.themeToggle.addEventListener("click", () => {
      state.theme = state.theme === "dark" ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", state.theme);
      applyLanguage(false);
    });

    els.noteSearch.addEventListener("input", (e) => {
      state.searchQuery = e.target.value;
      renderChapterList();
    });

    els.btnPrevCh.addEventListener("click", () => openChapter(state.chapterIdx - 1));
    els.btnNextCh.addEventListener("click", () => openChapter(state.chapterIdx + 1));
    els.lightbox.addEventListener("click", () => els.lightbox.classList.remove("open"));
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape") els.lightbox.classList.remove("open");
    });

    bindControlEvents();
    recomputeCore();
    applyLanguage(true);
    requestAnimationFrame(animLoop);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
