# מיני-פרויקט: קודי Reed–Solomon, פענוח Berlekamp–Welch ופענוח רשימה Sudan

מימוש של מקודד ומפענחי Reed–Solomon מעל שדות סופיים ($\mathbb{F}_q$) בפייתון באמצעות `galois` ו-`numpy`, הכולל השוואה בין **פענוח יחיד (Berlekamp–Welch)** לבין **פענוח רשימה (Sudan)**, בדיקות אימות והרצת ניסויים על תצורות פרמטרים שונות.

---

## מבנה הפרויקט

* **`rs_core.py`** — קידוד הודעות פולינומיאליות מדרגה קטנה מ-$k$ על וקטור נקודות $\alpha \in \mathbb{F}_q^n$, חישוב מרחק המינג (`hamming_distance`) והזרקת שגיאות (`inject_errors`).
* **`decoders.py`** — פותרי מערכות לינאריות ומרחב אפס מעל $\mathbb{F}_q$ (`_solve_linear_gf`, `_nullspace_basis_gf`), מפענח **Berlekamp–Welch** (`berlekamp_welch_decode`) ומפענח רשימה **Sudan** (`sudan_list_decode`).
* **`validation.py`** — סקריפט בדיקות מול מפענח סורק (`brute_force_decode`) על קודים קטנים.
* **`experiments.py`** — הרצת ניסויי שגיאות והשוואה בין תצורות שונות ($q, n, k, D$, מספר שגיאות), שמירת קובצי CSV והפקת גרף.
* **`experiment_results.csv` ו-`decoding_comparison.png`** — תוצאות סריקת השגיאות (`0`–`4`) והגרף עבור התצורה הבסיסית $\mathbb{F}_{11}, n=7, k=2$[cite: 1].
* **`multi_config_results.csv`** — תוצאות ההשוואה בין מספר תצורות פרמטרים שונות.

---

## עקרונות הפענוח

עבור קוד Reed–Solomon באורך בלוק $n$, ממד $k$ ושדה $\mathbb{F}_q$:
* המרחק המינימלי של הקוד הוא $d = n - k + 1$.
* גבול הפענוח היחיד של Berlekamp–Welch הוא:
  $$t = \left\lfloor \frac{n - k}{2} \right\rfloor$$
* **Berlekamp–Welch** פותר מערכת לינארית מעל $\mathbb{F}_q$ למציאת מונה $N(x)$ ומכנה שגיאה $E(x)$ ומשחזר את $f(x)$ כאשר מספר השגיאות עד $t$.
* **Sudan List Decoding** בונה פולינום דו-משתני $Q(x, y) \neq 0$ במשקל מונומים $a + b(k-1) \le D$ המתאפס בנקודות $(\alpha_i, y_i)$, ומאתר פולינומי מועמדים $f(x)$ מדרגה $< k$ המקיימים $Q(x, f(x)) = 0$ וברדיוס המרחק המוגדר, גם מעבר לגבול $t$.

---

## הרצה

```bash
python rs_core.py
python decoders.py
python validation.py
python experiments.py
```

---

## תוצאות וממצאים עיקריים

* **תצורת בסיס ($\mathbb{F}_{11}, n=7, k=2$, $t=2$) — `experiment_results.csv` ו-`decoding_comparison.png`:** ב-`0` עד `2` שגיאות שני המפענחים משחזרים ב-`100%` עם גודל רשימה ממוצע `1.00`, וב-`3`–`4` שגיאות בהרצה זו (`D=4` עם דגימה מצומצמת של מרחב האפס) שיעור ההצלחה הוא `0%` (`avg_list_size = 0.00`)[cite: 1].
* **השוואת תצורות — `multi_config_results.csv`:**
  * מעבר לגבול $t$ מבליט את ההבדל בין פענוח יחיד לפענוח רשימה (למשל `100%` הצלחה של Sudan ב-`3` שגיאות ב-`GF11_n7_k2_D3` וב-`GF13_n8_k3_D4` עם `avg_list_size ≈ 1.13`, לעומת `0%` ב-Berlekamp–Welch).
  * שינוי `D` ב-Sudan משפיע על גודל מרחב האפס ודרגת הפולינום; עם דגימה מצומצמת של וקטורים ממרחב האפס, ערך גבוה יותר (`D=4` מול `D=3` על $\mathbb{F}_{11}, n=7, k=2$) עשוי לפספס צירופים מאפסים.
  * הגדלת $k$ לאותו $n$ מקטינה את היתירות ואת $t$ (למשל $k=4, n=7 \implies t=1$) ומגבירה את הדרישה לנקודות הסכמה.