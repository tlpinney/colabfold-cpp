// The PDB the native writer fills: shared/af3/structure/pdb.js toPdb over a batch, with each atom's dense slot
// as its x coordinate (the exporter's template.pdb), so the native writer knows which coordinates go where.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "featurise.h"

namespace lf {

inline std::string padStart(const std::string& s, size_t n) { return s.size() >= n ? s : std::string(n - s.size(), ' ') + s; }
inline std::string padEnd(const std::string& s, size_t n) { return s.size() >= n ? s : s + std::string(n - s.size(), ' '); }

// Exact decimal fallback for toFixed (near half-way ties, large magnitudes, >6 digits, or non-finite values).
inline std::string toFixedExact(double v, int digits) {
  if (!std::isfinite(v)) return std::isnan(v) ? "NaN" : (v > 0 ? "Infinity" : "-Infinity");
  bool negative = v < 0;
  char buf[512];
  snprintf(buf, sizeof buf, "%.80f", std::fabs(v));     // glibc prints the exact binary value
  std::string s(buf);
  size_t dot = s.find('.');
  std::string whole = s.substr(0, dot), frac = s.substr(dot + 1);
  bool up = frac[digits] >= '5';
  std::string kept = whole + frac.substr(0, digits);
  if (up) {
    int i = (int)kept.size() - 1;
    while (i >= 0) { if (kept[i] == '9') { kept[i] = '0'; --i; } else { ++kept[i]; break; } }
    if (i < 0) kept = "1" + kept;
  }
  std::string intPart = kept.substr(0, kept.size() - digits), fracPart = kept.substr(kept.size() - digits);
  std::string out = intPart + (digits > 0 ? "." + fracPart : "");
  return (negative ? "-" : "") + out;     // (-0.0001).toFixed(3) is "-0.000" in JavaScript, and (-0).toFixed(3) "0.000"
}

// Zero-allocation fast path for Number.prototype.toFixed with optional left-padding:
// when |v| < 1e9, 0 <= digits <= 6, and |scaled - floor(scaled) - 0.5| > 1e-6, integer rounding is mathematically
// guaranteed identical to exact binary-to-decimal rounding (tie away from zero); all boundary cases fall back to toFixedExact.
inline void appendFixed(std::string& out, double v, int digits, int padWidth = 0) {
  static constexpr double kPow10[7] = {1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0, 1000000.0};
  if (std::isfinite(v) && digits >= 0 && digits <= 6) {
    const double a = std::fabs(v);
    if (a < 1e9) {
      const double scaled = a * kPow10[digits];
      const double fl = std::floor(scaled);
      const double rem = scaled - fl;
      if (std::fabs(rem - 0.5) > 1e-6) {
        int64_t val = (int64_t)fl + (rem >= 0.5 ? 1 : 0);
        char tmp[32];
        int n = 0;
        if (digits > 0) {
          for (int d = 0; d < digits; ++d) {
            tmp[n++] = (char)('0' + (val % 10));
            val /= 10;
          }
          tmp[n++] = '.';
        }
        do {
          tmp[n++] = (char)('0' + (val % 10));
          val /= 10;
        } while (val > 0);
        if (v < 0.0) tmp[n++] = '-';
        if (padWidth > n) out.append((size_t)(padWidth - n), ' ');
        for (int i = n - 1; i >= 0; --i) out.push_back(tmp[i]);
        return;
      }
    }
  }
  std::string s = toFixedExact(v, digits);
  if (padWidth > (int)s.size()) out.append((size_t)(padWidth - (int)s.size()), ' ');
  out.append(s);
}

// Number.prototype.toFixed: the double's EXACT decimal value rounded at `digits`, a tie going up (away from zero in
// magnitude, which is what "the larger n" means for the absolute value) - printf rounds a tie to even
inline std::string toFixed(double v, int digits) {
  std::string out;
  out.reserve(24);
  appendFixed(out, v, digits, 0);
  return out;
}

inline void appendIntPadStart(std::string& out, int v, int width) {
  char tmp[16];
  int n = 0;
  unsigned int u = v < 0 ? (0u - (unsigned int)v) : (unsigned int)v;
  do {
    tmp[n++] = (char)('0' + (u % 10u));
    u /= 10u;
  } while (u > 0u);
  if (v < 0) tmp[n++] = '-';
  if (width > n) out.append((size_t)(width - n), ' ');
  for (int i = n - 1; i >= 0; --i) out.push_back(tmp[i]);
}

inline const char* proteinThreeLetter(char code) {
  switch (code) {
    case 'A': return "ALA"; case 'R': return "ARG"; case 'N': return "ASN"; case 'D': return "ASP";
    case 'C': return "CYS"; case 'Q': return "GLN"; case 'E': return "GLU"; case 'G': return "GLY";
    case 'H': return "HIS"; case 'I': return "ILE"; case 'L': return "LEU"; case 'K': return "LYS";
    case 'M': return "MET"; case 'F': return "PHE"; case 'P': return "PRO"; case 'S': return "SER";
    case 'T': return "THR"; case 'W': return "TRP"; case 'Y': return "TYR"; case 'V': return "VAL";
    default:  return "UNK";
  }
}

// shared/af3/structure/pdb.js linkLine: the LINK record joining two atom records (or their heads) - name 13-16,
// residue name 18-20, chain 22, residue number 23-26, the second end from column 43
inline std::string linkLine(const std::string& a, const std::string& b) {
  auto end = [](const std::string& r) { return r.substr(12, 4) + " " + r.substr(17, 3) + " " + r.substr(21, 6); };
  return "LINK        " + end(a) + std::string(15, ' ') + end(b);
}

// shared/af3/structure/pdb.js pdbLinkRecords: LINK records for declared bonds over a PDB's own atom records, each end
// (chain letter, residue, atom) as the records spell it - BioEmu2's writer, which has no batch
struct LinkEnd { std::string chain; int residue; std::string atom; };
inline std::vector<std::string> pdbLinkRecords(const std::vector<std::string>& records,
                                               const std::vector<std::pair<LinkEnd, LinkEnd>>& bonds) {
  std::vector<std::string> lines;
  if (bonds.empty()) return lines;
  std::map<std::string, std::string> byAtom;
  for (auto& r : records) {
    if (r.rfind("ATOM", 0) != 0 && r.rfind("HETATM", 0) != 0) continue;
    std::string key = r.substr(21, 1) + ":" + std::to_string(std::stoi(r.substr(22, 4))) + ":" + trimWs(r.substr(12, 4));
    byAtom.emplace(key, r);
  }
  for (auto& [from, to] : bonds) {
    auto a = byAtom.find(from.chain + ":" + std::to_string(from.residue) + ":" + from.atom);
    auto c = byAtom.find(to.chain + ":" + std::to_string(to.residue) + ":" + to.atom);
    if (a != byAtom.end() && c != byAtom.end()) lines.push_back(linkLine(a->second, c->second));
  }
  return lines;
}

// Shared implementation for pdbText (positions != nullptr) and pdbTemplateText (positions == nullptr -> x=(float)slot, y=0, z=0).
inline std::string pdbTextImpl(const Batch& b, const float* positions,
                               const std::vector<DeclaredBond>* links) {
  static constexpr char CHAINS[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
  static constexpr int N_CHAINS = 62;
  const auto& symbols = elementSymbols();
  std::vector<const std::string*> componentOf((size_t)std::max(0, b.tokens), nullptr);
  for (const auto& s : b.ligandSpans) {
    for (int k = 0; k < s.count; ++k) {
      const int tok = s.from + k;
      if (tok >= 0 && tok < b.tokens) componentOf[(size_t)tok] = &s.code;
    }
  }
  for (const auto& s : b.modifiedSpans) {
    if (!s.standard) {
      for (int k = 0; k < s.count; ++k) {
        const int tok = s.from + k;
        if (tok >= 0 && tok < b.tokens) componentOf[(size_t)tok] = &s.code;
      }
    }
  }
  size_t liveAtoms = 0;
  for (int token = 0; token < b.tokens; ++token) {
    const int base = token * b.dense;
    for (int atom = 0; atom < b.dense; ++atom) {
      if (b.predDenseAtomMask[base + atom]) ++liveAtoms;
    }
  }
  std::string body;
  body.reserve(liveAtoms * 82 + (size_t)b.tokens * 4 + 64);
  std::map<std::string, std::string> headOf;     // (asym, residue, atom) -> its record's head, for the LINK records
  std::vector<int> serialOfToken((size_t)std::max(0, b.tokens), -1);
  int serial = 1;
  for (int token = 0; token < b.tokens; ++token) {
    const std::string* comp = componentOf[(size_t)token];
    const int residue = b.residueOfToken[token];
    const char chainCh = CHAINS[(b.asymId[token] - 1) % N_CHAINS];
    const int resIdx = b.residueIndex[token];
    char resCol[3] = {' ', ' ', ' '};
    if (comp) {
      const size_t n = std::min<size_t>(3, comp->size());
      for (size_t k = 0; k < n; ++k) resCol[k] = (*comp)[k];
    } else {
      const std::string* kind = residue >= 0 ? &b.chainKinds[(int)b.chainOfResidue[residue]] : nullptr;
      const char code = (residue >= 0 && residue < (int)b.sequence.size()) ? b.sequence[residue] : 0;
      if (kind && (*kind == "dna" || *kind == "rna") && code) {
        if (*kind == "dna") { resCol[0] = ' '; resCol[1] = 'D'; resCol[2] = code; }
        else                { resCol[0] = ' '; resCol[1] = ' '; resCol[2] = code; }
      } else {
        const char* tri = (residue >= 0 && residue < (int)b.sequence.size()) ? proteinThreeLetter(code) : "UNK";
        resCol[0] = tri[0]; resCol[1] = tri[1]; resCol[2] = tri[2];
      }
    }
    for (int atom = 0; atom < b.dense; ++atom) {
      const int slot = token * b.dense + atom;
      if (!b.predDenseAtomMask[slot]) continue;
      if (comp && atom == 0) serialOfToken[(size_t)token] = serial;
      char rawName[4];
      int rawLen = 0;
      for (int c = 0; c < 4; ++c) {
        const int chCode = b.displayAtomNameChars[slot * 4 + c];
        if (chCode > 0) rawName[rawLen++] = (char)(chCode + 32);
      }
      int a0 = 0, a1 = rawLen;
      while (a0 < a1 && (rawName[a0] == ' ' || rawName[a0] == '\t' || rawName[a0] == '\r' || rawName[a0] == '\n')) ++a0;
      while (a1 > a0 && (rawName[a1 - 1] == ' ' || rawName[a1 - 1] == '\t' || rawName[a1 - 1] == '\r' || rawName[a1 - 1] == '\n')) --a1;
      const int nameLen = a1 - a0;

      const size_t headStart = body.size();
      body.append(comp ? "HETATM" : "ATOM  ", 6);
      appendIntPadStart(body, serial % 100000, 5);
      body.push_back(' ');
      if (nameLen < 4) {
        body.push_back(' ');
        if (nameLen > 0) body.append(rawName + a0, (size_t)nameLen);
        for (int pad = nameLen + 1; pad < 4; ++pad) body.push_back(' ');
      } else {
        body.append(rawName + a0, 4);
      }
      body.push_back(' ');
      body.append(resCol, 3);
      body.push_back(' ');
      body.push_back(chainCh);
      const size_t rStart = body.size();
      appendIntPadStart(body, resIdx, 4);
      const size_t rLen = body.size() - rStart;
      if (rLen < 8) body.append(8 - rLen, ' ');     // (a fifth digit takes the insertion code's column)
      if (links) {
        const size_t headLen = body.size() - headStart;
        std::string key;
        key.reserve(20);
        appendIntPadStart(key, b.asymId[token] - 1, 0);
        key.push_back(':');
        appendIntPadStart(key, resIdx, 0);
        key.push_back(':');
        if (nameLen > 0) key.append(rawName + a0, (size_t)nameLen);
        headOf.emplace(std::move(key), body.substr(headStart, headLen));
      }
      if (positions) {
        appendFixed(body, (double)positions[slot * 3], 3, 8);
        appendFixed(body, (double)positions[slot * 3 + 1], 3, 8);
        appendFixed(body, (double)positions[slot * 3 + 2], 3, 8);
      } else {
        appendFixed(body, (double)(float)slot, 3, 8);
        body.append("   0.000   0.000", 16);
      }
      body.append("  1.00  0.00          ", 22);
      const int element = b.refElement[slot];
      if (element >= 1 && element <= (int)symbols.size()) {
        const std::string& sym = symbols[(size_t)(element - 1)];
        if (sym.size() < 2) body.append(2 - sym.size(), ' ');
        body.append(sym);
      } else {
        body.append(" C", 2);
      }
      body.push_back('\n');
      ++serial;
    }
    if (token + 1 < b.tokens && b.asymId[token + 1] != b.asymId[token]) body.append("TER\n", 4);
  }
  std::map<int, std::vector<int>> partners;
  auto bondsOf = [&](int from, const std::vector<CompBond>& bonds) {
    for (const auto& bd : bonds) {
      const int ta = from + bd.from, tc = from + bd.to;
      if (ta < 0 || ta >= b.tokens || tc < 0 || tc >= b.tokens) continue;
      const int sa = serialOfToken[(size_t)ta], sc = serialOfToken[(size_t)tc];
      if (sa < 0 || sc < 0) continue;
      partners[sa].push_back(sc);
      partners[sc].push_back(sa);
    }
  };
  for (const auto& s : b.ligandSpans) bondsOf(s.from, s.bonds);
  for (const auto& s : b.modifiedSpans) {
    if (!s.oneToken) { bondsOf(s.from, s.bonds); continue; }
    const int first = (s.from >= 0 && s.from < b.tokens && serialOfToken[(size_t)s.from] >= 0) ? serialOfToken[(size_t)s.from] : 0;     // (one token: a bond's ends are its slots, not the tokens after it)
    for (const auto& bd : s.bonds) {
      if (bd.from >= b.dense || bd.to >= b.dense) continue;
      partners[first + bd.from].push_back(first + bd.to);
      partners[first + bd.to].push_back(first + bd.from);
    }
  }
  for (const auto& [atom, bonded] : partners) {
    for (size_t start = 0; start < bonded.size(); start += 4) {
      // (a serial is five digits: past 99,999 atoms it wraps - as every serial field here - so the columns stay where
      // readers look; mmCIF holds such a fold whole)
      body.append("CONECT", 6);
      appendIntPadStart(body, atom % 100000, 5);
      for (size_t k = start; k < std::min(bonded.size(), start + 4); ++k) appendIntPadStart(body, bonded[k] % 100000, 5);
      body.push_back('\n');
    }
  }
  body.append("END\n", 4);
  if (links && !links->empty()) {
    std::string linkOut;
    for (const auto& bond : *links) {
      if (!bond.from.hasAtom || bond.from.atom.empty() || !bond.to.hasAtom || bond.to.atom.empty()) continue;
      auto a = headOf.find(std::to_string(bond.from.asym) + ":" + std::to_string(bond.from.residue) + ":" + bond.from.atom);
      auto c = headOf.find(std::to_string(bond.to.asym) + ":" + std::to_string(bond.to.residue) + ":" + bond.to.atom);
      if (a != headOf.end() && c != headOf.end()) {
        linkOut.append(linkLine(a->second, c->second));
        linkOut.push_back('\n');
      }
    }
    if (!linkOut.empty()) {
      linkOut.append(body);
      return linkOut;
    }
  }
  return body;
}

// toPdb's options.links: a LINK record per declared bond both of whose ends name an atom the batch wrote, keyed by
// (asymId - 1, residue_index, atom name) as shared/af3/structure/pdb.js linkRecords keys them; first, before the atoms
inline std::string pdbText(const Batch& b, const std::vector<float>& positions,
                           const std::vector<DeclaredBond>* links = nullptr) {
  return pdbTextImpl(b, positions.data(), links);
}

// the exporter's template.pdb: each atom's dense slot as its x coordinate
inline std::string pdbTemplateText(const Batch& b, const std::vector<DeclaredBond>* links = nullptr) {
  return pdbTextImpl(b, nullptr, links);
}

}  // namespace lf
