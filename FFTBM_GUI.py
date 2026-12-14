import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import math
import re
import traceback
import threading
import queue

try:
    from tkinterdnd2 import TkinterDnD, DND_FILES
    HAS_DND = True
except ImportError:
    HAS_DND = False


# ============================================================
#  1. FFT & DRHARM Logic — unchanged
# ============================================================

def fft_cooley_tukey(real, imag, n, inv=1):
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j >= bit:
            j -= bit
            bit >>= 1
        j += bit
        if i < j:
            real[i], real[j] = real[j], real[i]
            imag[i], imag[j] = imag[j], imag[i]
    len_step = 2
    while len_step <= n:
        half_step = len_step // 2
        theta = inv * 2.0 * np.pi / len_step
        w_real, w_imag = np.cos(theta), np.sin(theta)
        wp_real, wp_imag = 1.0, 0.0
        for m in range(half_step):
            for i in range(m, n, len_step):
                j = i + half_step
                T_real = real[j] * wp_real - imag[j] * wp_imag
                T_imag = real[j] * wp_imag + wp_real * imag[j]
                U_real, U_imag = real[i], imag[i]
                real[i], imag[i] = U_real + T_real, U_imag + T_imag
                real[j], imag[j] = U_real - T_real, U_imag - T_imag
            temp_wp_real = wp_real * w_real - wp_imag * w_imag
            wp_imag = wp_real * w_imag + wp_imag * w_real
            wp_real = temp_wp_real
        len_step *= 2
    return real, imag


def mimic_drharm_output(raw_real, raw_imag, nval):
    n = nval
    npsu2 = n // 2
    vect_real = np.zeros(n + 2, dtype=np.float64)
    vect_imag = np.zeros(n + 2, dtype=np.float64)
    un_sunp = 1.0 / n
    vect_real[0] = raw_real[0] * un_sunp
    vect_imag[1] = raw_imag[0] * un_sunp
    vect_real[n] = raw_real[npsu2] * un_sunp
    vect_imag[n + 1] = raw_imag[npsu2] * un_sunp
    for k in range(1, npsu2):
        ifr, ifrs_im = k, n - k
        vect_real[2 * k] = (raw_real[ifr] + raw_real[ifrs_im]) * un_sunp
        vect_imag[2 * k + 1] = (raw_imag[ifr] - raw_imag[ifrs_im]) * un_sunp
    return vect_real, vect_imag


# ============================================================
#  2. Core Processing — unchanged
# ============================================================

def calculate_nval(t_min, t_max, f_fix):
    delta_t = t_max - t_min
    n_min_float = max(2.0 * f_fix * delta_t, 2)
    nval = 1 << math.ceil(math.log2(n_min_float))
    return max(nval, 512)          # minimum 2^9 = 512


def robust_interpolation(time_col, param_col, start_time, end_time, nval):
    time = np.asarray(time_col, dtype=np.float64)
    param = np.asarray(param_col, dtype=np.float64)
    f = interp1d(time, param, kind='linear',
                 bounds_error=False,
                 fill_value=(param[0], param[-1]))
    new_time_points = np.linspace(start_time, end_time, nval,
                                  dtype=np.float64)
    return new_time_points, f(new_time_points)


def clean_data(time_arr, val_arr):
    mask = np.ones(len(val_arr), dtype=bool)
    for i in range(len(val_arr)):
        try:
            float(val_arr[i])
        except (ValueError, TypeError):
            mask[i] = False
    return (np.asarray(time_arr[mask], dtype=np.float64),
            np.asarray(val_arr[mask], dtype=np.float64))


def perform_fft_analysis(interp_param, nval, cutoff_freq, delta_t):
    raw_real, raw_imag = fft_cooley_tukey(
        np.array(interp_param, dtype=np.float64),
        np.zeros(nval, dtype=np.float64), nval)
    v_real, v_imag = mimic_drharm_output(raw_real, raw_imag, nval)
    npsu2 = nval // 2
    dfreq = 1.0 / delta_t
    aexmed_sum = 0.0
    count = 0
    spectrum_list = []
    for i in range(npsu2 + 1):
        if i == 0:
            r, im = v_real[0], v_imag[1]
        elif i == npsu2:
            r, im = v_real[nval], v_imag[nval + 1]
        else:
            r, im = v_real[2 * i], v_imag[2 * i + 1]
        freq = i * dfreq
        amp = np.sqrt(r ** 2 + im ** 2)
        spectrum_list.append((freq, amp))
        if freq <= cutoff_freq:
            aexmed_sum += amp
            count += 1
    avg_val = aexmed_sum / count if count > 0 else 0.0
    return avg_val, spectrum_list


# ============================================================
#  3. Analysis Driver  (+ three-factor weighting)
# ============================================================

def run_analysis_core(exp_path, cal_path, out_dir,
                      t_min, t_max, f_cut,
                      aa_step=40.0, do_mirror=True,
                      weights=None, log=print):
    """
    weights: dict[str, float] of FINAL NORMALIZED weights per parameter name.
    """
def run_analysis_core(exp_path, cal_path, out_dir,
                      t_min, t_max, f_cut,
                      f_fix=1.0, aa_step=40.0, do_mirror=True,
                      weights=None, log=print):
    """
    f_cut  : cut-off frequency  — controls which FFT bins count for AA
    f_fix  : fixed frequency    — controls NVAL (FFT resolution)
    weights: dict of FINAL NORMALIZED weights per parameter name.
    """
    if weights is None:
        weights = {}

    log("Reading input files …")
    header_df = pd.read_excel(exp_path, nrows=1, header=None)
    param_names = header_df.iloc[0, 1:].tolist()
    exp_df = pd.read_excel(exp_path, skiprows=1, header=None)
    cal_df = pd.read_excel(cal_path, skiprows=1, header=None)
    exp_time = exp_df.iloc[:, 0].values
    cal_time = cal_df.iloc[:, 0].values

    time_points_list = np.arange(t_min + aa_step, t_max, aa_step).tolist()
    if not time_points_list or time_points_list[-1] < t_max - 1e-9:
        time_points_list.append(t_max)
    time_points = np.array(time_points_list)

    nval_list, fs_list = [], []
    for t in time_points:
        n = calculate_nval(t_min, t, f_fix)      # ← f_fix here
        nval_list.append(n)
        fs_list.append(n / (t - t_min))

    log(f"NVAL range: {min(nval_list)} – {max(nval_list)}")
    log(f"Mirror: {'ON' if do_mirror else 'OFF'}  |  "
        f"AA step: {aa_step} s  |  Cutoff: {f_cut} Hz  |  "
        f"Fixed freq: {f_fix} Hz")

    summary_df = pd.DataFrame({
        "Time_End": time_points,
        "NVAL": nval_list,
        "FFT_Sampling_Freq_Hz": fs_list})

    skipped_params = []

    # ---------- per-parameter AA analysis ----------
    for col_idx, p_name in enumerate(param_names, start=1):
        clean_name = re.sub(r'[\\/*?:"<>|]', "_", str(p_name))
        log(f"Processing: {p_name}")
        try:
            exp_val_raw = exp_df.iloc[:, col_idx].values
            cal_val_raw = cal_df.iloc[:, col_idx].values
            exp_time_c, exp_val = clean_data(exp_time, exp_val_raw)
            cal_time_c, cal_val = clean_data(cal_time, cal_val_raw)
            log(f"  Exp {len(exp_val)}/{len(exp_val_raw)} valid, "
                f"Cal {len(cal_val)}/{len(cal_val_raw)} valid")

            if len(exp_val) < 2 or len(cal_val) < 2:
                log(f"  SKIPPING {p_name}: not enough data")
                skipped_params.append(p_name)
                summary_df[p_name] = [np.nan] * len(time_points)
                continue

            aa_hist = []
            last_spec_e = last_spec_d = None
            n_final = nval_list[-1]
            final_e = final_c = None
            final_dur = 0

            for idx, cur_t in enumerate(time_points):
                sn = nval_list[idx]
                sfn = sn * 2 if do_mirror else sn
                _, ei = robust_interpolation(exp_time_c, exp_val,
                                             t_min, cur_t, sn)
                _, ci = robust_interpolation(cal_time_c, cal_val,
                                             t_min, cur_t, sn)
                if do_mirror:
                    es = np.concatenate([ei, ei[::-1]])
                    cs = np.concatenate([ci, ci[::-1]])
                else:
                    es, cs = ei, ci

                td = (cur_t - t_min) * (2 if do_mirror else 1)
                aex, spe = perform_fft_analysis(es, sfn, f_cut, td)
                adi, spd = perform_fft_analysis(cs - es, sfn, f_cut, td)
                aa = adi / aex if aex > 1e-12 else 0
                aa_hist.append(aa)

                if abs(cur_t - t_max) < 1e-9:
                    last_spec_e, last_spec_d = spe, spd
                    final_e, final_c = es, cs
                    final_dur = td

            summary_df[p_name] = aa_hist

            # ── export FFT details ──
            if last_spec_e:
                fd = np.array([x[0] for x in last_spec_e])
                ae = np.array([x[1] for x in last_spec_e])
                ad = np.array([x[1] for x in last_spec_d])
                sdf = pd.DataFrame({"Frequency_Hz": fd,
                                    "Exp_Amplitude": ae,
                                    "Diff_Amplitude": ad})
                sp = os.path.join(out_dir, f"{clean_name}_fft_details.xlsx")
                with pd.ExcelWriter(sp) as wr:
                    sdf.to_excel(wr, sheet_name='Full_Spectrum', index=False)
                    sdf[fd <= f_cut].to_excel(
                        wr, sheet_name='Kept_Below_Cutoff', index=False)
                    sdf[fd > f_cut].to_excel(
                        wr, sheet_name='Rejected_Above_Cutoff', index=False)
                pd.DataFrame({
                    "Relative_Time": np.linspace(0, final_dur,
                                                 len(final_e)),
                    "Exp_Processed": final_e,
                    "Cal_Processed": final_c
                }).to_csv(os.path.join(
                    out_dir, f"{clean_name}_processed_input_data.csv"),
                    index=False)

            # ── per-parameter plots ──
            n_plot = max(n_final, 2048)
            fe = interp1d(exp_time_c, exp_val, kind='linear',
                          bounds_error=False,
                          fill_value=(exp_val[0], exp_val[-1]))
            fc = interp1d(cal_time_c, cal_val, kind='linear',
                          bounds_error=False,
                          fill_value=(cal_val[0], cal_val[-1]))
            th = np.linspace(t_min, t_max, n_plot)
            eh, ch = fe(th), fc(th)

            plt.figure(figsize=(10, 5))
            if do_mirror:
                ep = np.concatenate([eh, eh[::-1]])
                cp = np.concatenate([ch, ch[::-1]])
                tp = np.linspace(0, (t_max - t_min) * 2, len(ep))
                plt.axvline(x=t_max - t_min, color='r', linestyle=':',
                            label='Mirror Point')
            else:
                ep, cp = eh, ch
                tp = np.linspace(t_min, t_max, n_plot)
            plt.plot(tp, ep, label='Exp')
            plt.plot(tp, cp, '--', label='Cal')
            plt.title(f"Time Domain (NVAL={n_final}): {p_name}")
            plt.legend(); plt.grid(True)
            plt.savefig(os.path.join(out_dir, f"{clean_name}_mirrored.png"))
            plt.close()

            plt.figure(figsize=(10, 5))
            plt.plot(time_points, aa_hist, marker='o', color='tab:red')
            plt.title(f"AA Ratio Growth: {p_name}")
            plt.xlabel("Time (s)"); plt.ylabel("AA Ratio"); plt.grid(True)
            plt.savefig(os.path.join(out_dir, f"{clean_name}_aa_growth.png"))
            plt.close()

        except Exception as e:
            log(f"  ERROR {p_name}: {e}")
            log(traceback.format_exc())
            skipped_params.append(p_name)
            summary_df[p_name] = [np.nan] * len(time_points)

    # ================================================================
    #  POST-PROCESSING — Mean & Weighted-Mean AA (using normalized weights)
    # ================================================================
    valid_params = [p for p in param_names
                    if p not in skipped_params and p in summary_df.columns]

    if valid_params:
        log("── Post-processing ──")

        # Simple mean AA across parameters
        summary_df["AA_Mean"] = summary_df[valid_params].mean(axis=1)

        # Weighted mean AA: Σ(w_i * AA_i) / Σ(w_i), with w_i normalized weights
        aa_wmean = []
        for row_idx in range(len(time_points)):
            wa_s, w_s = 0.0, 0.0
            for p in valid_params:
                v = summary_df.at[row_idx, p]
                if pd.notna(v):
                    w = weights.get(str(p), 0.0)
                    wa_s += v * w
                    w_s += w
            aa_wmean.append(wa_s / w_s if w_s > 0 else np.nan)
        summary_df["AA_Weighted_Mean"] = aa_wmean

        log(f"Final Simple Mean AA:   "
            f"{summary_df['AA_Mean'].iloc[-1]:.6f}")
        log(f"Final Weighted Mean AA: "
            f"{summary_df['AA_Weighted_Mean'].iloc[-1]:.6f}")

        # Comparison plot
        plt.figure(figsize=(10, 5))
        plt.plot(time_points, summary_df["AA_Mean"].values,
                 marker='o', label="Simple Mean AA", color='tab:blue')
        plt.plot(time_points, summary_df["AA_Weighted_Mean"].values,
                 marker='s', label="Weighted Mean AA", color='tab:orange')
        plt.title("Average AA Ratio Over Time")
        plt.xlabel("Time (s)"); plt.ylabel("AA Ratio")
        plt.legend(); plt.grid(True)
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "aa_mean_comparison.png"), dpi=150)
        plt.close()
                # ── Final AA Summary Excel ──
        final_rows = []
        for p in valid_params:
            final_aa = summary_df[p].iloc[-1]
            w = weights.get(str(p), 0.0)
            final_rows.append({
                "Parameter": p,
                "Final_AA": final_aa,
                "Normalized_Weight": w,
                "Weighted_AA_Contribution": final_aa * w
            })

        final_summary_df = pd.DataFrame(final_rows)

        # Append summary rows
        summary_rows = pd.DataFrame([
            {"Parameter": "---", "Final_AA": None,
             "Normalized_Weight": None, "Weighted_AA_Contribution": None},
            {"Parameter": "Simple Mean AA (unweighted)",
             "Final_AA": summary_df['AA_Mean'].iloc[-1],
             "Normalized_Weight": None, "Weighted_AA_Contribution": None},
            {"Parameter": "Weighted Mean AA",
             "Final_AA": summary_df['AA_Weighted_Mean'].iloc[-1],
             "Normalized_Weight": None, "Weighted_AA_Contribution": None},
        ])
        final_summary_df = pd.concat([final_summary_df, summary_rows],
                                     ignore_index=True)

        final_summary_df.to_excel(
            os.path.join(out_dir, "final_aa_summary.xlsx"), index=False)
        log("Saved: final_aa_summary.xlsx")
    else:
        summary_df["AA_Mean"] = np.nan
        summary_df["AA_Weighted_Mean"] = np.nan
        log("No valid parameters for post-processing.")

    # Filtering efficiency summary
    filt_stats = []
    for p_name in param_names:
        cn = re.sub(r'[\\/*?:"<>|]', "_", str(p_name))
        fp = os.path.join(out_dir, f"{cn}_fft_details.xlsx")
        if os.path.exists(fp):
            fdf = pd.read_excel(fp, sheet_name='Full_Spectrum')
            kdf = pd.read_excel(fp, sheet_name='Kept_Below_Cutoff')
            ta = fdf['Exp_Amplitude'].sum()
            ka = kdf['Exp_Amplitude'].sum()
            filt_stats.append({
                "Parameter": p_name,
                "Total_Amplitude_Sum": ta,
                "Kept_Amplitude_Sum": ka,
                "Signal_Retained_Pct":
                    f"{ka / ta * 100:.2f}%" if ta > 0 else "0%"})
        else:
            filt_stats.append({
                "Parameter": p_name,
                "Total_Amplitude_Sum": "SKIPPED",
                "Kept_Amplitude_Sum": "SKIPPED",
                "Signal_Retained_Pct": "SKIPPED"})

    pd.DataFrame(filt_stats).to_excel(
        os.path.join(out_dir, "fft_filtering_efficiency_summary.xlsx"),
        index=False)
    summary_df.to_csv(
        os.path.join(out_dir, "aa_ratio_wide_summary.csv"), index=False)

    skip_msg = (f"\nSkipped: {skipped_params}" if skipped_params else "")
    log(f"Analysis complete.  Final NVAL: {nval_list[-1]}{skip_msg}")
    return skipped_params, nval_list[-1]


# ============================================================
#  4. GUI Widgets – including three-factor weights
# ============================================================

class PlaceholderEntry(ttk.Entry):
    def __init__(self, master, placeholder="", **kw):
        super().__init__(master, **kw)
        self.placeholder = placeholder
        self._is_ph = True
        self.insert(0, placeholder)
        self.configure(foreground="grey")
        self.bind("<FocusIn>", self._fi)
        self.bind("<FocusOut>", self._fo)

    def _fi(self, _=None):
        if self._is_ph:
            self.delete(0, "end")
            self.configure(foreground="black")
            self._is_ph = False

    def _fo(self, _=None):
        if not self.get().strip():
            self._is_ph = True
            self.insert(0, self.placeholder)
            self.configure(foreground="grey")

    def set_path(self, p):
        self._is_ph = False
        self.delete(0, "end")
        self.insert(0, p)
        self.configure(foreground="black")

    def get_value(self):
        return "" if self._is_ph else self.get().strip()


class ScrollableWeightFrame(ttk.LabelFrame):
    """
    Scrollable per-parameter weighting with 3 categories:

    - Experimental Accuracy
    - Safety Relevance
    - Primary Pressure Normalization
    plus:
    - Product = col1 * col2 * col3
    - Normalized Weight = Product / Σ(Product)
    """

    def __init__(self, master, **kw):
        super().__init__(master, **kw)

        # toolbar
        tb = ttk.Frame(self)
        tb.pack(fill="x", padx=5, pady=(5, 4))

        self.load_btn = ttk.Button(tb, text="Load Parameters")
        self.load_btn.pack(side="left", padx=(0, 10))

        ttk.Label(tb, text="Set All (EA, SR, PPN):").pack(
            side="left", padx=(10, 4))
        self._all_ea = tk.StringVar(value="1.0")
        self._all_sr = tk.StringVar(value="1.0")
        self._all_pp = tk.StringVar(value="1.0")
        ttk.Entry(tb, textvariable=self._all_ea, width=6).pack(
            side="left", padx=(0, 2))
        ttk.Entry(tb, textvariable=self._all_sr, width=6).pack(
            side="left", padx=(0, 2))
        ttk.Entry(tb, textvariable=self._all_pp, width=6).pack(
            side="left", padx=(0, 2))
        ttk.Button(tb, text="Apply", command=self._apply_all).pack(
            side="left", padx=(5, 0))

        # scroll area
        box = ttk.Frame(self)
        box.pack(fill="both", expand=True, padx=5, pady=(0, 5))

        self.canvas = tk.Canvas(box, highlightthickness=0, height=160)
        vs = ttk.Scrollbar(box, orient="vertical",
                           command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas)
        self.inner.columnconfigure(0, weight=1)

        self._cwin = self.canvas.create_window((0, 0), window=self.inner,
                                               anchor="nw")
        self.canvas.configure(yscrollcommand=vs.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        vs.pack(side="right", fill="y")

        self.inner.bind("<Configure>",
                        lambda _: self.canvas.configure(
                            scrollregion=self.canvas.bbox("all")))
        self.canvas.bind("<Configure>", self._resize_inner)
        self.canvas.bind("<Enter>", self._bind_wheel)
        self.canvas.bind("<Leave>", self._unbind_wheel)

        # storage
        self.param_names: list[str] = []
        self.ea_vars: dict[str, tk.StringVar] = {}
        self.sr_vars: dict[str, tk.StringVar] = {}
        self.pp_vars: dict[str, tk.StringVar] = {}
        self.prod_vars: dict[str, tk.StringVar] = {}
        self.norm_vars: dict[str, tk.StringVar] = {}

    # ── internal helpers ──

    def _resize_inner(self, evt):
        self.canvas.itemconfig(self._cwin, width=evt.width)

    def _bind_wheel(self, _):
        self.canvas.bind_all("<MouseWheel>", self._wheel)
        self.canvas.bind_all("<Button-4>", self._wheel)
        self.canvas.bind_all("<Button-5>", self._wheel)

    def _unbind_wheel(self, _):
        self.canvas.unbind_all("<MouseWheel>")
        self.canvas.unbind_all("<Button-4>")
        self.canvas.unbind_all("<Button-5>")

    def _wheel(self, evt):
        if evt.num == 4:
            self.canvas.yview_scroll(-1, "units")
        elif evt.num == 5:
            self.canvas.yview_scroll(1, "units")
        else:
            self.canvas.yview_scroll(-1 * (evt.delta // 120), "units")

    def _apply_all(self):
        ea = self._all_ea.get()
        sr = self._all_sr.get()
        pp = self._all_pp.get()
        for p in self.param_names:
            self.ea_vars[p].set(ea)
            self.sr_vars[p].set(sr)
            self.pp_vars[p].set(pp)
        self._recompute()

    # ── public API ──

    def load_parameters(self, names):
        # clear old widgets
        for w in self.inner.winfo_children():
            w.destroy()
        self.param_names = [str(n) for n in names]
        self.ea_vars.clear()
        self.sr_vars.clear()
        self.pp_vars.clear()
        self.prod_vars.clear()
        self.norm_vars.clear()

        # header row
        hdrs = ["Param", "Exp Accuracy", "Safety Relevance",
                "Prim Press Norm", "Product", "Normalized"]
        for j, h in enumerate(hdrs):
            ttk.Label(self.inner, text=h,
                      font=("", 9, "bold")).grid(
                row=0, column=j, sticky="w", padx=5, pady=(0, 2))
        ttk.Separator(self.inner, orient="horizontal").grid(
            row=1, column=0, columnspan=len(hdrs),
            sticky="ew", pady=(0, 3))

        # rows
        for i, nm in enumerate(self.param_names):
            r = i + 2
            ttk.Label(self.inner, text=f"{i+1} – {nm}").grid(
                row=r, column=0, sticky="w", padx=5, pady=1)

            ea_sv = tk.StringVar(value="1.0")
            sr_sv = tk.StringVar(value="1.0")
            pp_sv = tk.StringVar(value="1.0")
            prod_sv = tk.StringVar(value="")
            norm_sv = tk.StringVar(value="")

            ttk.Entry(self.inner, textvariable=ea_sv, width=8).grid(
                row=r, column=1, padx=3, pady=1)
            ttk.Entry(self.inner, textvariable=sr_sv, width=8).grid(
                row=r, column=2, padx=3, pady=1)
            ttk.Entry(self.inner, textvariable=pp_sv, width=8).grid(
                row=r, column=3, padx=3, pady=1)
            ttk.Entry(self.inner, textvariable=prod_sv, width=10,
                      state="readonly").grid(
                row=r, column=4, padx=3, pady=1)
            ttk.Entry(self.inner, textvariable=norm_sv, width=12,
                      state="readonly").grid(
                row=r, column=5, padx=3, pady=1)

            self.ea_vars[nm] = ea_sv
            self.sr_vars[nm] = sr_sv
            self.pp_vars[nm] = pp_sv
            self.prod_vars[nm] = prod_sv
            self.norm_vars[nm] = norm_sv

            # recompute when factors change
            for sv in (ea_sv, sr_sv, pp_sv):
                sv.trace_add("write", lambda *_, nm=nm: self._recompute_for(nm))

        self.inner.update_idletasks()
        self.canvas.configure(scrollregion=self.canvas.bbox("all"))
        self._recompute()  # initial products & normalized

    def has_parameters(self) -> bool:
        return len(self.param_names) > 0

    def _safe_float(self, s, default=1.0):
        try:
            return float(s)
        except ValueError:
            return default

    def _recompute_for(self, nm):
        ea = self._safe_float(self.ea_vars[nm].get(), 1.0)
        sr = self._safe_float(self.sr_vars[nm].get(), 1.0)
        pp = self._safe_float(self.pp_vars[nm].get(), 1.0)
        prod = ea * sr * pp
        self.prod_vars[nm].set(f"{prod:.6g}")
        # normalized will be updated in _recompute

        self._recompute()

    def _recompute(self):
        # compute total product
        products = {}
        total = 0.0
        for nm in self.param_names:
            prod = self._safe_float(self.prod_vars[nm].get(), 1.0)
            products[nm] = prod
            total += prod

        for nm in self.param_names:
            prod = products[nm]
            norm = prod / total if total > 0 else 0.0
            self.norm_vars[nm].set(f"{norm:.6g}")

    def get_final_weights(self) -> dict[str, float]:
        """
        Returns normalized weights per parameter name:

        normalized_i = product_i / Σ(product_j)
        """
        weights = {}
        total = 0.0
        products = {}
        for nm in self.param_names:
            prod = self._safe_float(self.prod_vars[nm].get(), 1.0)
            products[nm] = prod
            total += prod
        for nm, prod in products.items():
            w = prod / total if total > 0 else 0.0
            weights[nm] = w
        return weights

    def apply_from_excel(self, df, log_cb=None):
        """
        df: DataFrame of weighting factors.
        Expect:
          col0 = parameter number (1-based index)
          col1 = experimental accuracy
          col2 = safety relevance
          col3 = primary pressure normalization
        Additional columns are ignored.
        """
        # Only first 4 columns matter
        df = df.iloc[:, :4]
        # rows: parameter index 1..N
        for idx, row in df.iterrows():
            try:
                param_no = int(row.iloc[0])
            except (ValueError, TypeError):
                continue
            param_idx = param_no - 1
            if 0 <= param_idx < len(self.param_names):
                nm = self.param_names[param_idx]
                ea = row.iloc[1]
                sr = row.iloc[2]
                pp = row.iloc[3]
                self.ea_vars[nm].set(str(ea))
                self.sr_vars[nm].set(str(sr))
                self.pp_vars[nm].set(str(pp))
        self._recompute()
        if log_cb:
            log_cb("Applied weighting factors from Excel (first 4 columns).")


# ============================================================
#  5. Main Application
# ============================================================

class AnalysisApp:

    def __init__(self):
        self.root = TkinterDnD.Tk() if HAS_DND else tk.Tk()
        self.root.title("FFT AA-Ratio Analysis")
        self.root.geometry("820x880")
        self.root.minsize(760, 760)

        self._q = queue.Queue()
        self._running = False
        self._build_ui()
        self._poll()
        self.root.protocol("WM_DELETE_WINDOW", self._on_close)
        self.root.mainloop()

    # ── build UI ──────────────────────────────────────

    def _build_ui(self):
        m = ttk.Frame(self.root, padding=18)
        m.pack(fill="both", expand=True)
        for r in (6, 7):
            m.rowconfigure(r, weight=1)

        # Experimental
        ef = ttk.LabelFrame(m, text="Experimental Data", padding=(10, 8))
        ef.grid(row=0, column=0, columnspan=3, sticky="ew", pady=(0, 8))
        m.columnconfigure(0, weight=1)
        self.exp_entry = PlaceholderEntry(ef, placeholder="Datapath")
        self.exp_entry.pack(side="left", fill="x", expand=True, padx=(0, 8))
        ttk.Button(ef, text="Browse",
                   command=lambda: self._browse_file(self.exp_entry)).pack(
            side="right")
        if HAS_DND:
            self.exp_entry.drop_target_register(DND_FILES)
            self.exp_entry.dnd_bind(
                "<<Drop>>", lambda e: self._on_drop(e, self.exp_entry))

        # Calculation
        cf = ttk.LabelFrame(m, text="Calculation Data", padding=(10, 8))
        cf.grid(row=1, column=0, columnspan=3, sticky="ew", pady=(0, 8))
        self.cal_entry = PlaceholderEntry(cf, placeholder="Datapath")
        self.cal_entry.pack(side="left", fill="x", expand=True, padx=(0, 8))
        ttk.Button(cf, text="Browse",
                   command=lambda: self._browse_file(self.cal_entry)).pack(
            side="right")
        if HAS_DND:
            self.cal_entry.drop_target_register(DND_FILES)
            self.cal_entry.dnd_bind(
                "<<Drop>>", lambda e: self._on_drop(e, self.cal_entry))

        # Output directory
        of = ttk.LabelFrame(m, text="Output Data", padding=(10, 8))
        of.grid(row=2, column=0, columnspan=3, sticky="ew", pady=(0, 10))
        self.out_entry = PlaceholderEntry(of, placeholder="Datapath")
        self.out_entry.pack(side="left", fill="x", expand=True, padx=(0, 8))
        ttk.Button(of, text="Browse",
                   command=self._browse_out).pack(side="right")
        if HAS_DND:
            self.out_entry.drop_target_register(DND_FILES)
            self.out_entry.dnd_bind(
                "<<Drop>>", lambda e: self._on_drop_dir(e, self.out_entry))

        # Weighting-factor Excel file
        wf_ex = ttk.LabelFrame(m, text="Weighting Factor Excel (optional)",
                               padding=(10, 8))
        wf_ex.grid(row=3, column=0, columnspan=3, sticky="ew", pady=(0, 10))
        self.weight_file_entry = PlaceholderEntry(
            wf_ex, placeholder="Datapath (Number, ExpAcc, Safety, PrimPress)")
        self.weight_file_entry.pack(
            side="left", fill="x", expand=True, padx=(0, 8))
        ttk.Button(wf_ex, text="Browse",
                   command=self._browse_weight_file).pack(side="right")
        if HAS_DND:
            self.weight_file_entry.drop_target_register(DND_FILES)
            self.weight_file_entry.dnd_bind(
                "<<Drop>>",
                lambda e: self._on_drop(e, self.weight_file_entry))


        # Row 1: cutoff / fixed freq / start / end
        r1 = ttk.Frame(m)
        r1.grid(row=4, column=0, columnspan=3, sticky="w", pady=(0, 6))

        for lbl, default, idx in [("Cut-Off Frequency", "0.5", 0),
                                  ("Fixed Frequency",   "1.0", 1),
                                  ("Start Time",      "100.0", 2),
                                  ("End Time",       "10000.0", 3)]:
            lf = ttk.LabelFrame(r1, text=lbl, padding=5)
            lf.pack(side="left", padx=(0, 20))

            inner = ttk.Frame(lf)
            inner.pack()

            sv = tk.StringVar(value=default)
            ttk.Entry(inner, textvariable=sv, width=14).pack(side="left")

            # ── info button for Fixed Frequency ──
            if idx == 1:
                ttk.Button(
                    inner, text="?", width=2,
                    command=lambda: self._show_info(
                        "Fixed Frequency (f_fix)",
                        "Fixed Frequency (f_fix)\n"
                        "━━━━━━━━━━━━━━━━━━━━━━━━\n\n"
                        "Controls the FFT resolution by determining\n"
                        "NVAL — the number of equally spaced points\n"
                        "used for the Fast Fourier Transform.\n\n"
                        "Equation:\n"
                        "  NVAL = 2^⌈log₂(max(2 · f_fix · Δt, 2))⌉\n"
                        "  with minimum NVAL = 512  (2⁹)\n\n"
                        "Where:\n"
                        "  Δt  = End Time − Start Time\n"
                        "  f_fix = this value (Hz)\n\n"
                        "• Higher f_fix → larger NVAL → finer\n"
                        "  frequency resolution but slower.\n"
                        "• Must be ≥ Cut-Off Frequency.\n\n"
                        "Note: f_fix sets the resolution;\n"
                        "the Cut-Off Frequency separately controls\n"
                        "which frequency bins are included in the\n"
                        "AA ratio calculation."
                    )
                ).pack(side="left", padx=(4, 0))

            # ── info button for Cut-Off Frequency ──
            if idx == 0:
                ttk.Button(
                    inner, text="?", width=2,
                    command=lambda: self._show_info(
                        "Cut-Off Frequency (f_cut)",
                        "Cut-Off Frequency (f_cut)\n"
                        "━━━━━━━━━━━━━━━━━━━━━━━━\n\n"
                        "Controls which FFT frequency bins are\n"
                        "included in the AA ratio calculation.\n\n"
                        "Only amplitudes at frequencies ≤ f_cut\n"
                        "are summed:\n\n"
                        "  AA = Σ amp(f)  for f ≤ f_cut\n\n"
                        "Also used to separate kept vs. rejected\n"
                        "bins in the FFT detail exports."
                    )
                ).pack(side="left", padx=(4, 0))

            if idx == 0:
                self.freq_var = sv
            elif idx == 1:
                self.ffix_var = sv
            elif idx == 2:
                self.start_var = sv
            else:
                self.end_var = sv
                
                
        # Row 2: AA step / mirror
        r2 = ttk.Frame(m)
        r2.grid(row=5, column=0, columnspan=3, sticky="w", pady=(0, 10))

        aa_lf = ttk.LabelFrame(r2, text="AA Calc Interval (s)", padding=5)
        aa_lf.pack(side="left", padx=(0, 20))
        self.aa_step_var = tk.StringVar(value="500.0")
        ttk.Entry(aa_lf, textvariable=self.aa_step_var, width=14).pack()

        mi_lf = ttk.LabelFrame(r2, text="Signal Mirroring", padding=5)
        mi_lf.pack(side="left")
        self.mirror_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(mi_lf, text="Apply mirroring",
                        variable=self.mirror_var).pack(anchor="w")

        # Parameter Weights (three-factor)
        self.wf = ScrollableWeightFrame(m, text="Parameter Weights",
                                        padding=5)
        self.wf.grid(row=6, column=0, columnspan=3,
                     sticky="nsew", pady=(0, 8))
        self.wf.load_btn.configure(command=self._load_params_from_exp)

        # Log
        lf = ttk.LabelFrame(m, text="Log", padding=5)
        lf.grid(row=7, column=0, columnspan=3, sticky="nsew", pady=(0, 8))
        self.log_text = tk.Text(lf, height=6, state="disabled",
                                font=("Consolas", 9), bg="#fafafa",
                                wrap="word")
        sb = ttk.Scrollbar(lf, orient="vertical",
                           command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        self.log_text.pack(fill="both", expand=True)

        # Start button
        self.start_btn = ttk.Button(m, text="Start", command=self._on_start)
        self.start_btn.grid(row=8, column=0, sticky="w",
                            ipadx=20, ipady=4, pady=(0, 0))

        if not HAS_DND:
            self._log("Tip: pip install tkinterdnd2  for drag & drop\n")

    # ── file helpers ──────────────────────────────────

    def _browse_file(self, entry):
        p = filedialog.askopenfilename(
            filetypes=[("Excel files", "*.xlsx *.xls")])
        if p:
            entry.set_path(p)

    def _browse_out(self):
        p = filedialog.askdirectory(title="Select Output Directory")
        if p:
            self.out_entry.set_path(p)

    def _browse_weight_file(self):
        p = filedialog.askopenfilename(
            title="Select Weighting Factor Excel",
            filetypes=[("Excel files", "*.xlsx *.xls")])
        if p:
            self.weight_file_entry.set_path(p)

    def _show_info(self, title, message):
        """Show a simple informational pop-up."""
        messagebox.showinfo(title, message)

    def _on_drop(self, evt, entry):
        p = evt.data.strip()
        if p.startswith("{"):
            p = p[1:p.index("}")]
        entry.set_path(p.strip('"').strip("'"))

    def _on_drop_dir(self, evt, entry):
        p = evt.data.strip()
        if p.startswith("{"):
            p = p[1:p.index("}")]
        p = p.strip('"').strip("'")
        if os.path.isfile(p):
            p = os.path.dirname(p)
        entry.set_path(p)

    # ── parameter loading & weight Excel ──────────────

    def _load_params_from_exp(self):
        ep = self.exp_entry.get_value()
        if not ep:
            messagebox.showerror("Error",
                                 "Select the Experimental file first.")
            return
        if not os.path.isfile(ep):
            messagebox.showerror("Error", f"File not found:\n{ep}")
            return
        try:
            hdf = pd.read_excel(ep, nrows=1, header=None)
            names = hdf.iloc[0, 1:].tolist()
            self.wf.load_parameters(names)
            self._log(f"Loaded {len(names)} parameters.")

            # If a weight file is already selected, apply it
            wf_path = self.weight_file_entry.get_value()
            if wf_path and os.path.isfile(wf_path):
                try:
                    wdf = pd.read_excel(wf_path, header=None)
                    self.wf.apply_from_excel(wdf, log_cb=self._log)
                except Exception as e:
                    self._log(f"Error reading weight Excel: {e}")
        except Exception as e:
            messagebox.showerror("Error",
                                 f"Cannot read parameters:\n{e}")

    # ── logging / polling ─────────────────────────────

    def _log(self, msg):
        self.log_text.configure(state="normal")
        self.log_text.insert("end", msg + "\n")
        self.log_text.see("end")
        self.log_text.configure(state="disabled")

    def _tlog(self, msg):
        self._q.put(msg)

    def _poll(self):
        while not self._q.empty():
            self._log(self._q.get_nowait())
        self.root.after(100, self._poll)

    def _on_close(self):
        if self._running:
            if messagebox.askokcancel("Quit", "Analysis running. Quit?"):
                self.root.destroy()
        else:
            self.root.destroy()

    # ── Start analysis ────────────────────────────────

    def _on_start(self):
        ep = self.exp_entry.get_value()
        cp = self.cal_entry.get_value()
        od = self.out_entry.get_value()

        # basic checks
        for label, val in [("Experimental file", ep),
                           ("Calculation file", cp),
                           ("Output directory", od)]:
            if not val:
                messagebox.showerror("Error", f"Please set: {label}")
                return
        if not os.path.isfile(ep):
            messagebox.showerror("Error", f"Not found:\n{ep}"); return
        if not os.path.isfile(cp):
            messagebox.showerror("Error", f"Not found:\n{cp}"); return
        if not os.path.isdir(od):
            try:
                os.makedirs(od, exist_ok=True)
                self._log(f"Created: {od}")
            except OSError as e:
                messagebox.showerror("Error", str(e)); return

        # numeric fields
        try:
            fc = float(self.freq_var.get())
            ff = float(self.ffix_var.get())
            t0 = float(self.start_var.get())
            t1 = float(self.end_var.get())
            aa_s = float(self.aa_step_var.get())
        except ValueError:
            messagebox.showerror(
                "Error",
                "Cut-off, Fixed Freq, Start, End and AA interval "
                "must be numbers.")
            return
        if t0 >= t1:
            messagebox.showerror("Error", "Start Time must be < End Time.")
            return
        if aa_s <= 0:
            messagebox.showerror("Error", "AA interval must be > 0.")
            return
        if ff < fc:
            messagebox.showerror(
                "Error",
                "Fixed Frequency must be ≥ Cut-Off Frequency.")
            return

        # weights
        if not self.wf.has_parameters():
            self._log("No parameter weights loaded; loading from header.")
            self._load_params_from_exp()
        weights = self.wf.get_final_weights()
        if not weights:
            self._log("No weights; all will be zero. Check settings.")

        do_mirror = self.mirror_var.get()

        self.start_btn.configure(state="disabled")
        self._running = True
        self._log("━" * 50)

        threading.Thread(
            target=self._run,
            args=(ep, cp, od, t0, t1, fc, ff, aa_s, do_mirror, weights),
            daemon=True).start()

    def _run(self, ep, cp, od, t0, t1, fc, ff, aa_s, mir, weights):
        try:
            skipped, nf = run_analysis_core(
                ep, cp, od, t0, t1, fc,
                f_fix=ff, aa_step=aa_s, do_mirror=mir,
                weights=weights, log=self._tlog)
            sm = f"\nSkipped: {skipped}" if skipped else ""
            self.root.after(
                0, lambda: messagebox.showinfo(
                    "Done", f"Complete.  Final NVAL: {nf}{sm}"))
        except Exception as e:
            self._tlog(f"FATAL:\n{traceback.format_exc()}")
            self.root.after(0, lambda: messagebox.showerror("Error", str(e)))
        finally:
            self._running = False
            self.root.after(
                0, lambda: self.start_btn.configure(state="normal"))


# ============================================================
if __name__ == "__main__":
    AnalysisApp()
    
