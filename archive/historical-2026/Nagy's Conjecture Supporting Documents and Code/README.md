# Nagy’s Conjecture — Supporting Documents & Code

This package accompanies the paper:

**Nagy’s Conjecture (Revised): Equidistribution and the 2-adic Mechanism Behind Healing**  
Stephen L. Nagy (with AI collaborators), September 2025.

---

## 📄 1. Main Paper & Background Reference
- `Nagys_Conjecture.pdf` — Final paper.  
- `Nagys_Conjecture9-1-25.tex` — LaTeX source for reproducibility.  
- `Collatz_conjecture.pdf` — Standard background reference (Wikipedia Collatz Conjecture article).  

The paper introduces **Nagy’s Conjecture**:  
- Dangerous cycles appear only for small m.  
- Within finitely many lifts (≤ 12), all cycles heal via equidistribution.  
- Once equidistributed, \(\bar{t}(C) = 2\), making all cycles safe.

---

## 💻 2. Python Scripts

All scripts are Python 3.9+ and use only the standard library. Run from this folder with:

```bash
python <script>.py [options]
```

Sorted by name:

### `Continued_Fraction_Expansion.py`
- Computes the continued fraction expansion of constants (notably log2(3)).  
- Useful for rational approximations and bounds.  
- Example:  
  ```bash
  python Continued_Fraction_Expansion.py
  ```

### `Dangerous_Cycle_Analyzer.py`
- Scans for dangerous cycles at given moduli 2^m.  
- Supports lifting to check healing at higher modulus.  
- Example:  
  ```bash
  python Dangerous_Cycle_Analyzer.py --m-start 10 --m-end 22 --lift-to 22 > Dangerous_Cycles.txt
  ```
- Output includes cycle length, avg_t, residues, and healing behavior.

### `Integer_Cycle_Checker.py`
- Searches for integer (global) Collatz cycles beyond the trivial loop.  
- Example:  
  ```bash
  python Integer_Cycle_Checker.py
  ```
- Output: No non-trivial cycles up to 10^7.

### `Modular_Obstructions_Checker.py`
- Explores cycles modulo arbitrary bases (e.g. 2^m).  
- Useful for confirming obstructions and cycle structures.  
- Example:  
  ```bash
  python Modular_Obstructions_Checker.py --m 22
  ```

### `syracuse_analysis_1_1000.py`
- Comprehensive scan across moduli 2^m, up to very large values.  
- Parallelized sampling for ultra-high moduli (using all cores).  
- Example:  
  ```bash
  python syracuse_analysis_1_1000.py --m-start 10 --m-end 104 > Comprehensive_Syracuse_Dynamics.txt
  ```
- Confirms healing window and equidistribution up to m=1000.

---

## 📊 3. Data Logs & Output Records

Collected from the scripts above:

- `Dangerous_Cycles.txt` — Detailed dangerous cycles at m=10,11,12,20, all healed by m=22.  
- `Comprehensive_Syracuse_Dynamics_8-30.txt` — Full sweep up to m=30; summary table included.  
- `SYRACUSE_DYNAMICS_DIVE_up_to_816.txt` — Early deep dive runs.  
- `SYRACUSE_DYNAMICS_STUDY_FOR_HIGH_MODULI_31-100.txt` — Parallel study of very high moduli (m=31 to 100), confirming all cycles safe.

---

## 🔑 Reproducibility

To regenerate the main results:

```bash
# Recreate dangerous cycles log
python Dangerous_Cycle_Analyzer.py --m-start 10 --m-end 22 --lift-to 22 > Dangerous_Cycles.txt

# Recreate comprehensive dynamics sweep
python syracuse_analysis_1_1000.py --m-start 10 --m-end 104 > Comprehensive_Syracuse_Dynamics.txt

# Optional: Check integer cycles
python Integer_Cycle_Checker.py
```

---

## 📌 Citation

If you use this work, please cite:

```
S.L. Nagy, *Nagy’s Conjecture (Revised): Equidistribution and the 2-adic Mechanism Behind Healing*, 2025.
```
