/**
 * CRISPRScope — CRISPR gRNA Design, Doench-Inspired On-Target & Hsu-Zhang MIT Off-Target Engine
 */

const CrisprEngine = (() => {
  const COMP = { A: "T", T: "A", G: "C", C: "G" };

  // Hsu et al. (2013) Nature Biotechnology 31:827-832 exact 20-nt MIT mismatch weights (5'->3')
  // Higher weight = mismatch strongly disrupts cleavage; (1 - W[p]) = residual off-target activity
  const MIT_WEIGHTS = [
    0.000, 0.000, 0.014, 0.000, 0.000,
    0.395, 0.317, 0.000, 0.389, 0.079,
    0.445, 0.508, 0.613, 0.851, 0.732,
    0.828, 0.615, 0.804, 0.685, 0.583
  ];

  const NUCLEASES = {
    spcas9: {
      name: "SpCas9",
      pamLabel: "NGG",
      pamSide: "3prime", // spacer followed by PAM
      spacerLen: 20,
      pamLen: 3,
      cutOffsetFromPam: -3, // 3 bp upstream of PAM
      matchPam: (p) => p.length === 3 && p[1] === "G" && p[2] === "G",
      matchOffTargetPam: (p) => {
        if (p.length !== 3) return 0;
        if (p[1] === "G" && p[2] === "G") return 1.0; // Canonical NGG
        if (p[1] === "A" && p[2] === "G") return 0.25; // Non-canonical NAG off-target
        return 0;
      }
    },
    spcas9ng: {
      name: "SpCas9-NG",
      pamLabel: "NGN",
      pamSide: "3prime",
      spacerLen: 20,
      pamLen: 3,
      cutOffsetFromPam: -3,
      matchPam: (p) => p.length === 3 && p[1] === "G",
      matchOffTargetPam: (p) => (p.length === 3 && p[1] === "G" ? 1.0 : 0)
    },
    sacas9: {
      name: "SaCas9",
      pamLabel: "NNGRRT",
      pamSide: "3prime",
      spacerLen: 21,
      pamLen: 6,
      cutOffsetFromPam: -3,
      matchPam: (p) => p.length === 6 && p[2] === "G" && (p[3] === "A" || p[3] === "G") && (p[4] === "A" || p[4] === "G") && p[5] === "T",
      matchOffTargetPam: (p) => (p.length === 6 && p[2] === "G" && (p[3] === "A" || p[3] === "G") && (p[4] === "A" || p[4] === "G") && p[5] === "T" ? 1.0 : 0)
    },
    cas12a: {
      name: "Cas12a (Cpf1)",
      pamLabel: "TTTV",
      pamSide: "5prime", // PAM followed by spacer
      spacerLen: 23,
      pamLen: 4,
      cutOffsetFromPam: 19, // staggered cut ~18/23 nt downstream of PAM
      matchPam: (p) => p.length === 4 && p[0] === "T" && p[1] === "T" && p[2] === "T" && p[3] !== "T",
      matchOffTargetPam: (p) => (p.length === 4 && p[0] === "T" && p[1] === "T" && p[2] === "T" && p[3] !== "T" ? 1.0 : 0)
    }
  };

  function parseFasta(raw, defaultName = "Hedef_Lokus") {
    const lines = String(raw || "").split(/\r?\n/);
    let header = defaultName;
    const chunks = [];
    for (const line of lines) {
      const t = line.trim();
      if (!t) continue;
      if (t.startsWith(">")) {
        if (!chunks.length) header = t.slice(1).trim() || header;
        continue;
      }
      chunks.push(t);
    }
    const seq = chunks.join("").toUpperCase().replace(/[^ATGC]/g, "");
    return { header, sequence: seq };
  }

  function reverseComplement(seq) {
    let out = "";
    for (let i = seq.length - 1; i >= 0; i--) {
      out += COMP[seq[i]] || "N";
    }
    return out;
  }

  function calcGC(seq) {
    if (!seq.length) return 0;
    let gc = 0;
    for (let i = 0; i < seq.length; i++) if (seq[i] === "G" || seq[i] === "C") gc++;
    return (gc / seq.length) * 100;
  }

  function hasSelfHairpin(spacer) {
    // Check >= 4 bp internal inverted repeat with loop >= 3
    const n = spacer.length;
    for (let i = 0; i <= n - 11; i++) {
      const sub = spacer.slice(i, i + 4);
      const rc = reverseComplement(sub);
      if (spacer.indexOf(rc, i + 7) !== -1) return true;
    }
    return false;
  }

  function hasScaffoldInterference(spacer) {
    // Complementary to Cas9 tracrRNA repeat core GTTTTAGAGC
    const rcCore = reverseComplement("GTTTTAGAGC"); // GCTCTAAAAC
    for (let i = 0; i <= rcCore.length - 5; i++) {
      if (spacer.includes(rcCore.slice(i, i + 5))) return true;
    }
    return false;
  }

  /**
   * Doench (2016) Rule Set 2-inspired biophysical & positional on-target score (0-100)
   */
  function scoreOnTarget(spacer, pam, nuc) {
    const gc = calcGC(spacer);
    const warnings = [];
    let score = 58;

    // 1. Optimal GC% window (45-65% peak)
    if (gc >= 45 && gc <= 65) score += 15;
    else if (gc >= 35 && gc <= 75) score += 6;
    else if (gc < 30 || gc > 80) {
      score -= 18;
      warnings.push("Aşırı GC%");
    } else {
      score -= 6;
    }

    // 2. Positional preferences relative to PAM
    if (nuc.pamSide === "3prime") {
      const last = spacer[spacer.length - 1];     // pos 20 (-1 from PAM)
      const penult = spacer[spacer.length - 2];   // pos 19 (-2 from PAM)
      const pos16 = spacer[spacer.length - 5];    // pos 16 (-5 from PAM)
      const pos1 = spacer[0];                     // 5' start

      if (last === "G") score += 10;
      else if (last === "C") score -= 10;
      else if (last === "T") score -= 5;

      if (penult === "G" || penult === "A") score += 4;
      else if (penult === "T") score -= 4;

      if (pos16 === "C") score += 5;
      else if (pos16 === "G") score -= 2;

      if (pos1 === "G") score += 3; // U6 transcription initiation
      if (pam[0] === "C") score += 3; // CGG PAM bonus (Doench 2016)
      else if (pam[0] === "T") score -= 3;
    } else {
      // Cas12a: seed is 5' PAM-proximal positions 1-8
      if (spacer[0] === "C" || spacer[0] === "G") score += 6;
      if (spacer[7] === "G" || spacer[7] === "C") score += 4;
      if (pam === "TTTC" || pam === "TTTA") score += 4;
    }

    // 3. Seed region GC balance (8 nt proximal to PAM)
    const seed = nuc.pamSide === "3prime" ? spacer.slice(-8) : spacer.slice(0, 8);
    const seedGC = calcGC(seed);
    if (seedGC >= 37.5 && seedGC <= 75) score += 6;
    else if (seedGC < 25 || seedGC > 87.5) {
      score -= 9;
      warnings.push("Dengesiz Seed GC");
    }

    // 4. U6 Pol III termination signal (TTTT)
    const hasPolyT = spacer.includes("TTTT");
    if (hasPolyT) {
      score -= 22;
      warnings.push("Pol III TTTT");
    }

    // 5. G-quadruplex / homopolymer runs
    if (spacer.includes("GGGG")) {
      score -= 10;
      warnings.push("GGGG Kümesi");
    } else if (/AAAA|CCCC/.test(spacer)) {
      score -= 5;
      warnings.push("Homopolimer");
    }

    // 6. Self-complementarity / scaffold pairing
    if (hasSelfHairpin(spacer)) {
      score -= 8;
      warnings.push("İç Hairpin");
    }
    if (nuc.pamSide === "3prime" && hasScaffoldInterference(spacer)) {
      score -= 6;
      warnings.push("Scaffold Etkileşimi");
    }

    return {
      onTarget: Math.max(5, Math.min(99, Math.round(score))),
      gc,
      seed,
      hasPolyT,
      warnings
    };
  }

  /**
   * Extract all PAM-adjacent sites from a sequence (both + and - strands) for either target or off-target pool
   */
  function extractSites(seq, sourceLabel, nuc, offTargetMode = false) {
    const sites = [];
    const L = seq.length;
    const totalLen = nuc.spacerLen + nuc.pamLen;
    if (L < totalLen) return sites;

    const matcher = offTargetMode ? nuc.matchOffTargetPam : (p) => (nuc.matchPam(p) ? 1.0 : 0);

    // + strand scan
    for (let i = 0; i <= L - totalLen; i++) {
      const pam = nuc.pamSide === "3prime"
        ? seq.slice(i + nuc.spacerLen, i + totalLen)
        : seq.slice(i, i + nuc.pamLen);
      const pamWeight = matcher(pam);
      if (pamWeight > 0) {
        const spacer = nuc.pamSide === "3prime"
          ? seq.slice(i, i + nuc.spacerLen)
          : seq.slice(i + nuc.pamLen, i + totalLen);
        const cutPos = nuc.pamSide === "3prime"
          ? i + nuc.spacerLen + nuc.cutOffsetFromPam
          : i + nuc.pamLen + nuc.cutOffsetFromPam;
        sites.push({
          source: sourceLabel,
          strand: "+",
          start: i + 1,
          end: i + totalLen,
          cutPos: Math.max(1, Math.min(L, cutPos)),
          spacer,
          pam,
          pamWeight
        });
      }
    }

    // - strand scan (via reverse complement, mapped back to + strand 1-based coords)
    const rc = reverseComplement(seq);
    for (let i = 0; i <= L - totalLen; i++) {
      const pam = nuc.pamSide === "3prime"
        ? rc.slice(i + nuc.spacerLen, i + totalLen)
        : rc.slice(i, i + nuc.pamLen);
      const pamWeight = matcher(pam);
      if (pamWeight > 0) {
        const spacer = nuc.pamSide === "3prime"
          ? rc.slice(i, i + nuc.spacerLen)
          : rc.slice(i + nuc.pamLen, i + totalLen);
        const fwdEnd = L - i;
        const fwdStart = L - (i + totalLen) + 1;
        const cutInRc = nuc.pamSide === "3prime"
          ? i + nuc.spacerLen + nuc.cutOffsetFromPam
          : i + nuc.pamLen + nuc.cutOffsetFromPam;
        const cutPos = L - cutInRc;
        sites.push({
          source: sourceLabel,
          strand: "-",
          start: fwdStart,
          end: fwdEnd,
          cutPos: Math.max(1, Math.min(L, cutPos)),
          spacer,
          pam,
          pamWeight
        });
      }
    }

    return sites;
  }

  /**
   * Hsu et al. (2013) MIT Pairwise Off-Target Cutting Risk
   */
  function calcMitPairRisk(guideSpacer, otSpacer, pamWeight, pamSide) {
    const n = guideSpacer.length;
    const mismatches = [];
    for (let i = 0; i < n; i++) {
      if (guideSpacer[i] !== otSpacer[i]) {
        mismatches.push(i);
        if (mismatches.length > 4) return null;
      }
    }
    const m = mismatches.length;
    if (m === 0) {
      // Exact duplicate site elsewhere in locus/paralog -> maximal off-target risk!
      return { mismatches: [], count: 0, risk: 1.0 * pamWeight };
    }

    // Map position i into 20-nt Hsu weight index (PAM-proximal at right index 19)
    let prod = 1.0;
    const mappedPositions = [];
    for (const pos of mismatches) {
      let wIdx;
      if (pamSide === "3prime") {
        // Align 3' PAM-proximal end to MIT_WEIGHTS[19]
        const distFromPam = n - 1 - pos;
        wIdx = Math.max(0, Math.min(19, 19 - distFromPam));
      } else {
        // Cas12a: 5' end is PAM-proximal -> mirror into high-weight indices
        wIdx = Math.max(0, Math.min(19, 19 - pos));
      }
      mappedPositions.push(wIdx);
      prod *= (1 - MIT_WEIGHTS[wIdx]);
    }

    let meanDist = 19;
    if (m > 1) {
      let distSum = 0;
      for (let k = 1; k < mappedPositions.length; k++) {
        distSum += Math.abs(mappedPositions[k] - mappedPositions[k - 1]);
      }
      meanDist = distSum / (m - 1);
    }

    const distFactor = 1 / (((19 - meanDist) / 19) * 4 + 1);
    const countFactor = 1 / (m * m);
    const risk = prod * distFactor * countFactor * pamWeight;
    return { mismatches, count: m, risk };
  }

  function buildCloningOligos(spacer, nuc) {
    if (nuc.pamSide === "3prime") {
      // Standard pX330 / pX459 BbsI Golden Gate cloning format
      const needsG = !spacer.startsWith("G");
      const top = needsG ? `5'-CACCG${spacer}-3'` : `5'-CACC${spacer}-3'`;
      const rc = reverseComplement(spacer);
      const bot = needsG ? `5'-AAAC${rc}C-3'` : `5'-AAAC${rc}-3'`;
      return { system: "BbsI (pX330 / pX459)", top, bot, addedG: needsG };
    }
    // Cas12a crRNA direct-repeat oligo format
    const top = `5'-AGAT${spacer}-3'`;
    const bot = `5'-AAAA${reverseComplement(spacer)}-3'`;
    return { system: "Cas12a crRNA (BsmBI)", top, bot, addedG: false };
  }

  function designGuides(targetSeq, bgSeq, nucleaseKey, filters) {
    const nuc = NUCLEASES[nucleaseKey] || NUCLEASES.spcas9;
    const rawGuides = extractSites(targetSeq, "Hedef", nuc, false);
    const targetPool = extractSites(targetSeq, "Hedef (İç)", nuc, true);
    const bgPool = bgSeq.length >= nuc.spacerLen + nuc.pamLen
      ? extractSites(bgSeq, "Paralog/Ref", nuc, true)
      : [];
    const offTargetPool = targetPool.concat(bgPool);

    const results = [];
    for (const g of rawGuides) {
      const on = scoreOnTarget(g.spacer, g.pam, nuc);
      if (on.gc < filters.minGc || on.gc > filters.maxGc) continue;
      if (filters.excludePolyT && on.hasPolyT) continue;

      // Off-target search across target (excluding self) + background paralog
      const offTargets = [];
      let sumRisk = 0;
      for (const cand of offTargetPool) {
        if (cand.source === "Hedef (İç)" && cand.strand === g.strand && cand.start === g.start) {
          continue; // skip self
        }
        const evalOt = calcMitPairRisk(g.spacer, cand.spacer, cand.pamWeight, nuc.pamSide);
        if (evalOt) {
          sumRisk += evalOt.risk;
          offTargets.push({
            source: cand.source,
            spacer: cand.spacer,
            pam: cand.pam,
            strand: cand.strand,
            start: cand.start,
            mismatchCount: evalOt.count,
            mismatches: evalOt.mismatches,
            risk: evalOt.risk
          });
        }
      }

      offTargets.sort((a, b) => b.risk - a.risk);
      const specificity = Math.round(100 / (1 + sumRisk * 4.5));
      const composite = Math.round(0.55 * on.onTarget + 0.45 * specificity);

      results.push({
        ...g,
        nuclease: nuc.name,
        pamSide: nuc.pamSide,
        gc: on.gc,
        seed: on.seed,
        hasPolyT: on.hasPolyT,
        warnings: on.warnings,
        onTarget: on.onTarget,
        specificity,
        composite,
        offTargetCount: offTargets.length,
        topOffTargets: offTargets.slice(0, 12),
        oligos: buildCloningOligos(g.spacer, nuc)
      });
    }

    results.sort((a, b) => b.composite - a.composite || b.specificity - a.specificity);
    results.forEach((r, i) => { r.rank = i + 1; });
    return { guides: results, poolSize: offTargetPool.length, nuclease: nuc };
  }

  // Real-world biological editing loci paired with authentic paralog off-target sequences
  const PRESETS = {
    hbb: {
      targetHeader: "Homo_sapiens_HBB_Exon1_SickleCell_Locus",
      targetSeq:
        "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACCATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGTTGGTATCAAGGTTACAAGACAGGTTTAAGGAGACCAATAGAAACTGGGCATGTGGAGACAGAGAAGACTCTTGGGTTTCTGATAGGCACTGACTCTCTCTGCCTATTGGTCTATTTTCCCACCCTTAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAG",
      bgHeader: "Homo_sapiens_HBD_DeltaGlobin_Paralog_OffTarget",
      bgSeq:
        "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACCATGGTGCATCTGACTCCTGAGGAGAAGACTGCTGTCAATGCCCTGTGGGGCAAAGTGAACGTGGATGCAGTTGGTGGTGAGGCCCTGGGCAGGTTGGTATCAAGGTTATAAGAGAGGCTCAAGGAGGCAAATGGAAACTGGGCATGTGTAGACAGAGAAGACTCTTGGGTTTCTGATAGGCACTGACTCTCTGTCCCTTGGGCTGTTTTCCTACCCTCAGATTACTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCTCTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAGGTGCTAGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAG"
    },
    brca1: {
      targetHeader: "Homo_sapiens_BRCA1_Exon11_Target_510bp",
      targetSeq:
        "GCTGCTTGTGAATTTTCTGAGACGGATGTAACAAATACTGAACATCATCAACCCAGTAATAATGATTTGAACACCACTGAGAAGCGTGCAGCTGAGAGGCATCCAGAAAAGTATCAGGGTAGTTCTGTTTCAAACTTGCATGTGGAGCCATGTGGCACAAATACTCATGCCAGCTCATTACAGCATGAGAACAGCAGTTTATTACTCACTAAAGACAGAATGAATGTAGAAAAGGCTGAATTCTGTAATAAAAGCAAACAGCCTGGCTTAGCAAGGAGCCAACATAACAGATGGGCTGGAAGTAAGGAAACATGTAATGATAGGCGGACTCCCAGCACAGAAAAAAAGGTAGATCTGAATGCTGATCCCCTGTGTGAGAGAAAAGAATGGAATAAGCAGAAACTGCCATGCTCAGAGAATCCTAGAGATACTGAAGATGTTCCTTGGATAACACTAAATAGCAGCATTCAGAAAGTTAATGAGTGGTTTTCCAGAAGTGATGAACTGTTAGGTTCTGATGAC",
      bgHeader: "Homo_sapiens_BRCA1P1_Homologous_Decoy_Region",
      bgSeq:
        "GCTGCTTGTGAATTTTCCGAGACGGATGTAACAAATACTGAGCATCATCAACCCAGTAATAATGATTTGAACACCACTGAGAAGCGTGCAGCCGAGAGGCATCCAGAAAAGTATCAGGGAAGTTCTGTTTCAAACTTGCATGTGGAGCCACGTGGCACAAATACTCATGCCAGCCCATTACAGCATGAGAACAGCAGTTTATTACTCACTAAAGACAGAATGAATGTAGAGAAGGCTGAATTCTGTAATAAAAGCAAACAGCCTGGCTTAGCAAGGAGCCAACATAATAGATGGGCTGGAAGTAAGGAAACATGTAATGATAGGCGGACTCCCAGTACAGAAAAAAAGGTAGATCTGAATGCTGATCCCCTGTGTGAGAGAAAAGAATGGAATAAGCAGAAACTGCCATGCTCAGAGAATCCTAGAGATACTGAAGATGTTCCTTGGATAACGCTAAATAGCAGCATTCAGAAAGTTAATGAGTGGTTTTCCAGAAGTGATGAACTGTTAGGTTCTGATGAC"
    },
    pcsk9: {
      targetHeader: "Homo_sapiens_PCSK9_Exon1_2_Editing_Window",
      targetSeq:
        "ATGGGCACCGTCAGCTCCAGGCGGTCCTGGTGGCCGCTGCCACTGCTGCTGCTGCTGCTGCTGCTCCTGGGTCCCGCGGGCGCCCGTGCGCAGGAGGACGAGGACGGCGACTACGAGGAGCTGGTGCTAGCCTTGCGTTCCGAGGAGGACGGCCTGGCCGAAGCACCCGAGCACGGAACCACAGCCACCTTCCACCGCTGCGCCAAGGATCCGTGGAGGTTGCCTGGCACCTACGTGGTGGTGCTGAAGGAGGAGACCCACCTCTCGCAGTCAGAGCGCACTGCCCGCCGCCTGCAGGCCCAGGCTGCCCGCCGGGGATACCTCACCAAGATCCTGCATGTCTTCCATGGCCTTCTTCCTGGCTTCCTGGTGAAGATGAGTGGCGACCTGCTGGAGCTGGCCTTGAAGTTGCCCCATGTCGACTACATCGAGGAGGACTCCTCTGTCTTTGCCCAGAGCATCCCGTGGAACCTGGAGCGGATTACCCCTCCACGGTACCGGGCGGATGAATACCAGCCCCCC",
      bgHeader: "PCSK9_Homologous_Background_Control",
      bgSeq:
        "ATGGGCACCGTCAGCTCCAGGCGGTCCTGGAGGCCGCTGCCACTGCTGCTGCTGCTCCTGCTGCTCCTGGGTCCCGCGGGCGCCCGTGCGCAGGAGGACGAGGATGGCGACTACGAGGAGCTGGTGCTAGCCCTGCGTTCCGAGGAGGACGGCCTGGCGGAAGCACCCGAGCACGGAACCACAGCCACCTTCCACCGCTGTGCCAAGGATCCGTGGAGGTTGCCTGGCACCTACGTGGTGGTGCTGAAGGAGGAGACCCACCTCTCCCAGTCAGAGCGCACTGCCCGCCGCCTCCAGGCCCAGGCTGCCCGCCGGGGATACCTCACCAAGATCCTGCATGTCTTCCACGGCCTTCTTCCTGGCTTCCTGGTG"
    }
  };

  return {
    NUCLEASES,
    PRESETS,
    parseFasta,
    reverseComplement,
    calcGC,
    designGuides
  };
})();

if (typeof window !== "undefined") {
  window.CrisprEngine = CrisprEngine;
}
