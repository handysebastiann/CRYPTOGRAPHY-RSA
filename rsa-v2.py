def int_sqrt(number):
    if number <= 0:
        return 0
    if number == 1:
        return 1
    x = number
    y = (x + 1) // 2
    while y < x:
        x = y
        y = (x + number // x) // 2
    return x


def format_approx_sqrt(number):
    limit = int_sqrt(number)
    if limit * limit == number:
        return f"{limit}.0", limit
    if number <= 10**12:
        approx = number ** 0.5
        return f"{approx:.1f}", limit
    return f"~{limit}", limit


def check_prime_detail(number):
    if number < 2:
        return False, None, 0
    limit = int_sqrt(number)
    if number == 2:
        return True, None, limit
    if number % 2 == 0:
        return False, 2, limit
    divisor = 3
    while divisor <= limit:
        if number % divisor == 0:
            return False, divisor, limit
        divisor += 2
    return True, None, limit


def is_prime(number):
    valid, _, _ = check_prime_detail(number)
    return valid


def fpb_with_steps(a, b):
    steps = []
    high, low = (a, b) if a >= b else (b, a)
    while low != 0:
        quotient = high // low
        remainder = high % low
        steps.append((high, low, quotient, remainder))
        high, low = low, remainder
    return high, steps


def fpb(a, b):
    result, _ = fpb_with_steps(a, b)
    return result


def prime_factorization_steps(number):
    steps = []
    factors = []
    current = number
    divisor = 2
    while divisor * divisor <= current:
        while current % divisor == 0:
            next_val = current // divisor
            steps.append((current, divisor, next_val))
            factors.append(divisor)
            current = next_val
        divisor = 3 if divisor == 2 else divisor + 2
    if current > 1:
        steps.append((current, current, 1))
        factors.append(current)
    return factors, steps


def format_linear_comb(coeff_a, val_a, coeff_b, val_b):
    first = f"{coeff_a} x {val_a}"
    if coeff_b >= 0:
        second = f"+ {coeff_b} x {val_b}"
    else:
        second = f"- {-coeff_b} x {val_b}"
    return f"1 = {first} {second}"


def mod_inverse_with_steps(e, phi):
    euclid_steps = []
    r_prev, r_curr = phi, e
    while r_curr != 0:
        q = r_prev // r_curr
        r_next = r_prev % r_curr
        euclid_steps.append((r_prev, r_curr, q, r_next))
        r_prev, r_curr = r_curr, r_next
        if r_next == 1:
            break

    if r_curr != 1 and (not euclid_steps or euclid_steps[-1][3] != 1):
        raise ValueError("Invers modular tidak ada karena FPB(e, phi) != 1.")

    back_steps = []
    last_a, last_b, last_q, _ = euclid_steps[-1]
    coeff_high = 1
    val_high = last_a
    coeff_low = -last_q
    val_low = last_b
    back_steps.append(format_linear_comb(coeff_high, val_high, coeff_low, val_low))

    idx = len(euclid_steps) - 2
    while idx >= 0:
        prev_a, prev_b, prev_q, _ = euclid_steps[idx]
        if coeff_low >= 0:
            sub_sign = f"+ {coeff_low}"
        else:
            sub_sign = f"- {-coeff_low}"
        back_steps.append(
            f"1 = {coeff_high} x {val_high} {sub_sign} x ({prev_a} - {prev_q} x {prev_b})"
        )
        new_coeff_high = coeff_low
        new_coeff_low = coeff_high - coeff_low * prev_q
        coeff_high, val_high = new_coeff_high, prev_a
        coeff_low, val_low = new_coeff_low, prev_b
        back_steps.append(format_linear_comb(coeff_high, val_high, coeff_low, val_low))
        idx -= 1

    if val_low == e:
        coeff_e, coeff_phi = coeff_low, coeff_high
    else:
        coeff_e, coeff_phi = coeff_high, coeff_low

    back_steps.append(
        f"Bentuk akhir Bezout: {format_linear_comb(coeff_e, e, coeff_phi, phi)}"
    )
    d = coeff_e % phi
    return d, coeff_e, coeff_phi, euclid_steps, back_steps


def mod_exp(base, exponent, modulus):
    if modulus == 1:
        return 0
    result = 1
    base = base % modulus
    while exponent > 0:
        if exponent % 2 == 1:
            result = (result * base) % modulus
        exponent //= 2
        base = (base * base) % modulus
    return result


def decompose_powers_of_two(exponent):
    all_powers = []
    active_powers = []
    power = 1
    remaining = exponent
    while remaining > 0:
        all_powers.append(power)
        if remaining % 2 == 1:
            active_powers.append(power)
        remaining //= 2
        power *= 2
    return all_powers, active_powers


def trace_mod_exp(base, exponent, modulus):
    if exponent == 0:
        return 1 % modulus, [], [], {}

    all_powers, active_powers = decompose_powers_of_two(exponent)
    val_1 = base % modulus
    power_values = {1: val_1}
    squaring_steps = []

    prev_val = val_1
    for p in all_powers[1:]:
        sq = prev_val * prev_val
        q = sq // modulus
        rem = sq % modulus
        squaring_steps.append((p, prev_val, sq, q, rem))
        power_values[p] = rem
        prev_val = rem

    combine_steps = []
    acc_exp = active_powers[0]
    acc_val = power_values[acc_exp]
    for p in active_powers[1:]:
        p_val = power_values[p]
        prod = acc_val * p_val
        q = prod // modulus
        rem = prod % modulus
        new_exp = acc_exp + p
        combine_steps.append((acc_exp, p, new_exp, acc_val, p_val, prod, q, rem))
        acc_exp = new_exp
        acc_val = rem

    return acc_val, squaring_steps, combine_steps, power_values


def print_single_mod_exp_detail(base, exponent, modulus, in_sym, out_sym):
    result, sq_steps, comb_steps, p_vals = trace_mod_exp(base, exponent, modulus)
    _, active_powers = decompose_powers_of_two(exponent)
    desc_powers = list(reversed(active_powers))

    sum_str = " + ".join(str(p) for p in desc_powers)
    factor_str = " x ".join(f"{base}^{p}" for p in desc_powers)
    print(f"\nRincian Modular Exponentiation ({out_sym} = {base}^{exponent} mod {modulus}):")
    print(f"1) Pecah pangkat ke jumlah pangkat 2:")
    print(f"   {exponent} = {sum_str}  ->  {base}^{exponent} = {factor_str} (mod {modulus})")

    print(f"2) Kuadrat berulang modulo {modulus}:")
    if base >= modulus:
        q1 = base // modulus
        print(f"   {base}^1 mod {modulus} : {base} = ({q1} x {modulus}) + {p_vals[1]} -> {p_vals[1]}")
    else:
        print(f"   {base}^1 mod {modulus} = {p_vals[1]}")
    for p, prev_val, sq, q, rem in sq_steps:
        print(f"   {base}^{p} mod {modulus} : {prev_val} x {prev_val} = {sq} = ({q} x {modulus}) + {rem} -> {rem}")

    print(f"3) Penggabungan hasil kali modulo {modulus}:")
    if not comb_steps:
        only_p = active_powers[0]
        print(f"   {out_sym} = {base}^{only_p} mod {modulus} = {result}")
    else:
        for prev_e, p, new_e, left_v, right_v, prod, q, rem in comb_steps:
            label = out_sym if new_e == exponent else f"{in_sym}^{new_e}"
            print(
                f"   {label} = {in_sym}^{prev_e} x {in_sym}^{p} mod {modulus} : "
                f"{left_v} x {right_v} = {prod} = ({q} x {modulus}) + {rem} -> {rem}"
            )
    return result


def print_paired_columns_table(row_labels, col_headers, col_cells_list, extra_col=None):
    total_cols = len(col_headers)
    idx = 0
    while idx < total_cols:
        pair_headers = col_headers[idx : idx + 2]
        pair_cells = col_cells_list[idx : idx + 2]
        is_last_chunk = (idx + 2) >= total_cols
        attach_extra = extra_col is not None and is_last_chunk and len(pair_headers) == 1

        w0 = max([len(row_labels[0])] + [len(r) for r in row_labels[1:]]) + 3
        w1 = max([len(pair_headers[0])] + [len(c) for c in pair_cells[0]]) + 3
        header_line = f"  {row_labels[0]:<{w0}}{pair_headers[0]:<{w1}}"
        if len(pair_headers) == 2:
            w2 = max([len(pair_headers[1])] + [len(c) for c in pair_cells[1]]) + 2
            header_line += f"{pair_headers[1]:<{w2}}"
        elif attach_extra:
            extra_header, extra_vals = extra_col
            w2 = max([len(extra_header)] + [len(v) for v in extra_vals]) + 2
            header_line += f"{extra_header:<{w2}}"

        print("\n" + header_line)
        print("  " + "-" * (len(header_line) - 2))
        for r_idx in range(len(row_labels) - 1):
            line = f"  {row_labels[r_idx + 1]:<{w0}}{pair_cells[0][r_idx]:<{w1}}"
            if len(pair_headers) == 2:
                line += f"{pair_cells[1][r_idx]}"
            elif attach_extra:
                line += f"{extra_col[1][r_idx]}"
            print(line)

        if extra_col is not None and is_last_chunk and not attach_extra:
            extra_header, extra_vals = extra_col
            print(f"\n  {row_labels[0]:<{w0}}{extra_header}")
            print("  " + "-" * (w0 + len(extra_header) + 6))
            for r_idx in range(len(row_labels) - 1):
                print(f"  {row_labels[r_idx + 1]:<{w0}}{extra_vals[r_idx]}")

        idx += 2


def safe_code_to_label(code):
    if code == 32:
        return "[spasi]"
    if (33 <= code <= 126) or (160 <= code <= 0x10FFFF):
        return chr(code)
    if 0 <= code < 160:
        return f"[CTRL-{code}]"
    return "[non-teks]"


def safe_codes_to_string(codes):
    chars = []
    for code in codes:
        if code in (9, 10, 13) or (32 <= code <= 126) or (160 <= code <= 0x10FFFF):
            chars.append(chr(code))
        else:
            chars.append("?")
    return "".join(chars)


def print_batch_mod_exp_tables(values, exponent, modulus, in_sym, out_sym, ascii_decode=False):
    all_powers, active_powers = decompose_powers_of_two(exponent)
    desc_powers = list(reversed(active_powers))
    sum_str = " + ".join(str(p) for p in desc_powers)
    prod_str = " x ".join(f"{in_sym}" if p == 1 else f"{in_sym}^{p}" for p in active_powers)

    print(
        f"  Rumus: {out_sym} = {in_sym}^{exponent} mod {modulus}. "
        f"Karena {exponent} = {sum_str}, maka {in_sym}^{exponent} = {prod_str}."
    )
    print(f"  Setiap hasil perkalian langsung diambil sisanya modulo {modulus}.")

    traces = [trace_mod_exp(v, exponent, modulus) for v in values]
    results = [t[0] for t in traces]

    if len(all_powers) > 16 or len(values) > 30:
        print(
            f"  (Detail tabel per pangkat disingkat karena terdapat {len(values)} blok "
            f"dan {len(all_powers)} langkah pangkat 2.)"
        )
        return results

    row_first_header = "M" if in_sym == "M" else "Ciphertext"
    row_labels = [row_first_header] + [
        str(v) if in_sym == "M" else f"C = {v}" for v in values
    ]

    if len(all_powers) > 1:
        sq_headers = [f"{in_sym}^{p} mod {modulus}" for p in all_powers[1:]]
        sq_cols = []
        for s_idx in range(len(all_powers) - 1):
            col = []
            for t in traces:
                _, prev_val, sq, q, rem = t[1][s_idx]
                col.append(f"{prev_val}x{prev_val} = {sq} = ({q}x{modulus})+{rem} -> {rem}")
            sq_cols.append(col)
        print_paired_columns_table(row_labels, sq_headers, sq_cols)

    extra_ascii = None
    if ascii_decode:
        extra_ascii = ("Kode ASCII -> Huruf", [f"{m} -> {safe_code_to_label(m)}" for m in results])

    if len(active_powers) > 1:
        comb_headers = []
        comb_cols = []
        num_comb = len(active_powers) - 1
        for c_idx in range(num_comb):
            prev_e, p, new_e, _, _, _, _, _ = traces[0][2][c_idx]
            left_lbl = in_sym if prev_e == 1 else f"{in_sym}^{prev_e}"
            right_lbl = in_sym if p == 1 else f"{in_sym}^{p}"
            if c_idx == num_comb - 1:
                comb_headers.append(f"{out_sym} = {left_lbl} x {right_lbl} mod {modulus}")
            else:
                comb_headers.append(f"{in_sym}^{new_e} = {left_lbl} x {right_lbl}")

            col = []
            for t in traces:
                _, _, _, left_v, right_v, prod, q, rem = t[2][c_idx]
                col.append(f"{left_v}x{right_v} = {prod} = ({q}x{modulus})+{rem} -> {rem}")
            comb_cols.append(col)
        print_paired_columns_table(row_labels, comb_headers, comb_cols, extra_col=extra_ascii)
    elif extra_ascii is not None:
        single_header = [f"{out_sym} = {in_sym}^{exponent} mod {modulus}"]
        single_col = [[f"{v}^{exponent} mod {modulus} -> {r}" for v, r in zip(values, results)]]
        print_paired_columns_table(row_labels, single_header, single_col, extra_col=extra_ascii)

    return results


def input_int(prompt):
    while True:
        raw_value = input(prompt).strip()
        try:
            return int(raw_value)
        except ValueError:
            print("  [!] Input harus berupa bilangan bulat. Coba lagi.")


def input_prime_with_explanation(prompt):
    while True:
        candidate = input_int(prompt)
        if candidate < 2:
            print(f"  [!] {candidate} bukan bilangan prima (syarat prima: bilangan bulat > 1).")
            continue
        valid, factor, limit = check_prime_detail(candidate)
        sqrt_str, _ = format_approx_sqrt(candidate)
        if valid:
            if candidate <= 3:
                print(
                    f"  [Bukti Prima] {candidate} > 1 dan hanya habis dibagi 1 serta {candidate} "
                    f"-> {candidate} adalah bilangan prima (OK)"
                )
            else:
                print(
                    f"  [Bukti Prima] sqrt({candidate}) ~= {sqrt_str} (uji pembagi sampai {limit}) "
                    f"-> tidak ada yang membagi habis -> {candidate} bilangan prima (OK)"
                )
            return candidate
        quotient = candidate // factor
        print(
            f"  [!] {candidate} BUKAN bilangan prima: sqrt({candidate}) ~= {sqrt_str} "
            f"(uji pembagi sampai {limit}), habis dibagi {factor} "
            f"({candidate} = {factor} x {quotient}, sisa 0)."
        )


def input_non_empty_text(prompt):
    while True:
        text = input(prompt)
        if text:
            return text
        print("  [!] Pesan tidak boleh kosong.")


def input_ciphertext_list(prompt, modulus):
    while True:
        raw = input(prompt).strip()
        if not raw:
            print("  [!] Input ciphertext tidak boleh kosong.")
            continue
        cleaned = raw.replace(",", " ")
        tokens = [tok for tok in cleaned.split(" ") if tok]
        if not tokens:
            print("  [!] Masukkan minimal satu angka ciphertext.")
            continue
        numbers = []
        valid = True
        for tok in tokens:
            try:
                val = int(tok)
            except ValueError:
                print(f"  [!] '{tok}' bukan bilangan bulat yang valid.")
                valid = False
                break
            if not (0 <= val < modulus):
                print(f"  [!] Nilai ciphertext {val} di luar rentang 0 <= C < {modulus}.")
                valid = False
                break
            numbers.append(val)
        if valid:
            return numbers


def find_sample_e_candidates(phi, max_count=8):
    candidates = []
    distinct_key_candidates = []
    cand = 2
    while cand < phi and len(candidates) < max_count:
        if fpb(cand, phi) == 1:
            candidates.append(cand)
            d_cand, _, _, _, _ = mod_inverse_with_steps(cand, phi)
            if d_cand != cand:
                distinct_key_candidates.append(cand)
        cand += 1
    return candidates, distinct_key_candidates


def has_any_distinct_d(phi):
    limit = phi if phi <= 500 else 500
    cand = 2
    while cand < limit:
        if fpb(cand, phi) == 1:
            d_cand, _, _, _, _ = mod_inverse_with_steps(cand, phi)
            if d_cand != cand:
                return True
        cand += 1
    return False


def generate_keys(owner_label="Pemilik Kunci"):
    print(f"\n================ PEMBENTUKAN KUNCI RSA ({owner_label.upper()}) ================")

    while True:
        print("\n[Langkah 1] Pemilihan Dua Bilangan Prima Berbeda (p dan q)")
        p = input_prime_with_explanation("Masukkan bilangan prima pertama (p): ")
        q = input_prime_with_explanation("Masukkan bilangan prima kedua   (q): ")
        if p == q:
            print("  [!] Nilai p dan q harus berbeda (p != q). Silakan ulangi.")
            continue
        n = p * q
        phi = (p - 1) * (q - 1)
        if phi <= 2:
            print("  [!] Nilai phi(n) terlalu kecil (<= 2). Pilih bilangan prima yang lebih besar.")
            continue
        break

    print("\n[Langkah 2] Menghitung Modulus (n)")
    print(f"  n = p x q = {p} x {q} = {n}")
    print("  (Modulus n dipakai pada Public Key maupun Private Key, boleh diketahui umum)")

    print("\n[Langkah 3] Menghitung Fungsi Totient Euler phi(n)")
    print(f"  phi(n) = (p - 1) x (q - 1) = ({p} - 1) x ({q} - 1) = {p - 1} x {q - 1} = {phi}")
    print("  (Nilai phi(n) wajib dirahasiakan karena dapat dipakai mencari private key d)")

    print("\n[Langkah 4] Menentukan Public Exponent (e)")
    print(f"  Syarat: 1 < e < {phi} dan FPB(e, {phi}) = 1 (e relatif prima dengan phi(n))")
    candidates, distinct_cands = find_sample_e_candidates(phi)
    if candidates:
        cand_str = ", ".join(str(c) for c in candidates)
        print(f"  Contoh kandidat e yang relatif prima dengan {phi}: {cand_str}")
        if distinct_cands:
            rec_str = ", ".join(str(c) for c in distinct_cands)
            print(f"  Rekomendasi kandidat (menghasilkan e != d)       : {rec_str}")

    can_have_distinct = has_any_distinct_d(phi)

    while True:
        e = input_int(f"Masukkan pilihan nilai e (1 < e < {phi}): ")
        if not (1 < e < phi):
            print(f"  [!] Nilai e harus memenuhi 1 < e < {phi}.")
            continue

        divisor, euclid_steps = fpb_with_steps(phi, e)
        print(f"  Uji FPB({e}, {phi}) dengan Algoritma Euclid (a = b x q + r):")
        for a_val, b_val, q_val, r_val in euclid_steps:
            suffix = " (sisa 0, berhenti)" if r_val == 0 else ""
            print(f"    {a_val} = {q_val} x {b_val} + {r_val}{suffix}")

        if divisor != 1:
            print(
                f"  [!] Sisa terakhir sebelum 0 adalah {divisor} -> FPB({e}, {phi}) = {divisor} "
                "(TIDAK relatif prima). Pilih e lain."
            )
            continue

        print(f"  -> Sisa terakhir sebelum 0 adalah 1, jadi FPB({e}, {phi}) = 1 (relatif prima) (OK)")

        d, coeff_e, _, inv_euclid, inv_back = mod_inverse_with_steps(e, phi)
        if d == e:
            print(
                f"  [Peringatan Keamanan] Pilihan e = {e} menghasilkan d = {d} (Public Key == Private Key)."
            )
            print("  Prinsip asimetris RSA: gunakan dua kunci berbeda (satu mengunci, satu membuka).")
            if can_have_distinct:
                retry = input("  Pilih nilai e lain agar e != d? (y/n, default y): ").strip().lower()
                if retry != "n":
                    continue
            else:
                print(
                    f"  (Catatan: Untuk phi(n) = {phi}, seluruh kandidat menghasilkan e == d. "
                    "Gunakan prima p, q lebih besar bila ingin e != d.)"
                )
        break

    print("\n[Langkah 5] Menentukan Private Exponent (d) via Extended Euclidean Algorithm")
    print(f"  Mencari d yang memenuhi: {e} x d === 1 (mod {phi})")
    print("  01 - Pembagian Euclid (sampai memperoleh sisa 1):")
    for a_val, b_val, q_val, r_val in inv_euclid:
        note = "  [sisa 1 tercapai]" if r_val == 1 else ""
        print(f"       {a_val} = {q_val} x {b_val} + {r_val}{note}")

    print("  02 - Substitusi Balik (menyusun 1 = e x x + phi(n) x y):")
    for line in inv_back:
        print(f"       {line}")

    print("  03 - Hasil dan Pemeriksaan Kongruensi:")
    if coeff_e < 0:
        print(f"       Koefisien e = {coeff_e} -> diambil positif modulo {phi}: d = {coeff_e} mod {phi} = {d}")
    else:
        print(f"       d = {coeff_e} mod {phi} = {d}")

    ed_prod = e * d
    ed_quot = ed_prod // phi
    ed_rem = ed_prod % phi
    print(f"       Cek: e x d = {e} x {d} = {ed_prod} = ({ed_quot} x {phi}) + {ed_rem}")
    print(f"       Sisa pembagian = {ed_rem} -> {ed_prod} mod {phi} = {ed_rem} (BENAR)")

    print("\n---------------- HASIL PEMBENTUKAN KUNCI ----------------")
    print(f"  PUBLIC KEY  (disebarkan) : (e, n) = ({e}, {n})  -> dipakai untuk Enkripsi")
    print(f"  PRIVATE KEY (rahasia)    : (d, n) = ({d}, {n})  -> dipakai untuk Dekripsi")
    print(f"  Dirahasiakan pemilik     : p = {p}, q = {q}, phi(n) = {phi}, d = {d}")
    print("---------------------------------------------------------")

    return {
        "p": p,
        "q": q,
        "n": n,
        "phi": phi,
        "e": e,
        "d": d,
    }


def choose_public_key(keys):
    if keys is not None:
        print(f"\nPublic Key aktif di memori: (e, n) = ({keys['e']}, {keys['n']})")
        use_mem = input("Gunakan Public Key di memori ini? (y/n, default y): ").strip().lower()
        if use_mem != "n":
            return keys["e"], keys["n"]

    print("\nMasukkan Public Key penerima (e, n):")
    while True:
        e = input_int("  Masukkan eksponen publik (e > 1): ")
        n = input_int("  Masukkan modulus         (n > 1): ")
        if e > 1 and n > 1:
            return e, n
        print("  [!] Nilai e dan n harus lebih besar dari 1.")


def choose_private_key(keys):
    if keys is not None:
        print(f"\nPrivate Key pemilik tersedia di memori untuk modulus n = {keys['n']}.")
        use_mem = input("Gunakan Private Key di memori ini? (y/n, default y): ").strip().lower()
        if use_mem != "n":
            return keys["d"], keys["n"]

    print("\nMasukkan Private Key penerima (d, n):")
    while True:
        d = input_int("  Masukkan eksponen privat (d >= 1): ")
        n = input_int("  Masukkan modulus         (n > 1) : ")
        if d >= 1 and n > 1:
            return d, n
        print("  [!] Nilai d harus >= 1 dan n harus > 1.")


def print_ascii_conversion_table(plaintext, ascii_values, n):
    print(f"\nKonversi Pesan ke Kode ASCII & Verifikasi Syarat M < n (n = {n}):")
    print(f"  {'Huruf':<10}{'Kode ASCII (M)':<18}{'Syarat M < n'}")
    print("  " + "-" * 48)
    for ch, code in zip(plaintext, ascii_values):
        status = f"{code} < {n} (OK)" if code < n else f"{code} >= {n} (GAGAL - modulus n terlalu kecil)"
        print(f"  {safe_code_to_label(code):<10}{code:<18}{status}")


def run_standalone_encryption(keys, last_cipher):
    print("\n================ MENU ENKRIPSI MANDIRI (PENGIRIM) ================")
    print("Catatan: Proses enkripsi HANYA membutuhkan Public Key penerima (e, n).")
    e, n = choose_public_key(keys)

    print("\nPilih jenis data yang akan dienkripsi:")
    print("  1. Angka tunggal M (0 <= M < n)")
    print("  2. Pesan teks (konversi ASCII per karakter)")
    mode = input("Pilihan (1/2): ").strip()

    if mode == "1":
        while True:
            m_val = input_int(f"Masukkan angka plaintext M (0 <= M < {n}): ")
            if 0 <= m_val < n:
                break
            print(f"  [!] Syarat RSA: nilai M harus memenuhi 0 <= M < {n}.")

        c_val = print_single_mod_exp_detail(m_val, e, n, "M", "C")
        print("\nHasil Enkripsi Angka:")
        print(f"  Public Key (e, n) : ({e}, {n})")
        print(f"  Plaintext (M)     : {m_val}")
        print(f"  Ciphertext (C)    : {c_val}   [Siap dikirim lewat jaringan terbuka]")
        last_cipher["num"] = (c_val, n)

    elif mode == "2":
        plaintext = input_non_empty_text("Masukkan pesan teks yang akan dienkripsi: ")
        ascii_values = [ord(ch) for ch in plaintext]
        print_ascii_conversion_table(plaintext, ascii_values, n)

        invalid = [(ch, code) for ch, code in zip(plaintext, ascii_values) if code >= n]
        if invalid:
            ch, code = invalid[0]
            print(
                f"\n  [!] Enkripsi dibatalkan: karakter '{ch}' memiliki kode ASCII {code} >= n ({n})."
                "\n      Gunakan Public Key dengan modulus n yang lebih besar."
            )
            return

        print(f"\nProses Enkripsi Blok Karakter dengan Public Key ({e}, {n}):")
        ciphertext = print_batch_mod_exp_tables(ascii_values, e, n, "M", "C", ascii_decode=False)
        cipher_str = ", ".join(str(c) for c in ciphertext)
        mapping_str = ",  ".join(
            f"{safe_code_to_label(code)} -> {c}"
            for code, c in zip(ascii_values, ciphertext)
        )

        print("\nHasil Enkripsi Teks:")
        print(f"  Pemetaan Huruf : {mapping_str}")
        print(f"  Ciphertext     : {cipher_str}")
        last_cipher["text"] = (ciphertext, n)
    else:
        print("  [!] Pilihan sub-menu tidak valid.")


def run_standalone_decryption(keys, last_cipher):
    print("\n================ MENU DEKRIPSI MANDIRI (PENERIMA) ================")
    print("Catatan: Proses dekripsi menggunakan Private Key (d, n) milik penerima.")
    d, n = choose_private_key(keys)

    print("\nPilih jenis ciphertext yang diterima:")
    print("  1. Satu angka ciphertext C")
    print("  2. Deretan angka ciphertext (pesan teks ASCII)")
    mode = input("Pilihan (1/2): ").strip()

    if mode == "1":
        c_val = None
        if last_cipher["num"] is not None and last_cipher["num"][1] == n:
            saved_c = last_cipher["num"][0]
            use_saved = input(
                f"Gunakan ciphertext angka terakhir di jaringan (C = {saved_c})? (y/n, default y): "
            ).strip().lower()
            if use_saved != "n":
                c_val = saved_c

        if c_val is None:
            while True:
                c_val = input_int(f"Masukkan angka ciphertext C (0 <= C < {n}): ")
                if 0 <= c_val < n:
                    break
                print(f"  [!] Nilai C harus memenuhi 0 <= C < {n}.")

        m_val = print_single_mod_exp_detail(c_val, d, n, "C", "M")
        print("\nHasil Dekripsi Angka:")
        print(f"  Ciphertext (C)    : {c_val}")
        print(f"  Plaintext (M)     : {m_val}")

    elif mode == "2":
        cipher_list = None
        if last_cipher["text"] is not None and last_cipher["text"][1] == n:
            saved_list = last_cipher["text"][0]
            preview = ", ".join(str(c) for c in saved_list)
            use_saved = input(
                f"Gunakan ciphertext teks terakhir ({preview})? (y/n, default y): "
            ).strip().lower()
            if use_saved != "n":
                cipher_list = saved_list

        if cipher_list is None:
            cipher_list = input_ciphertext_list(
                "Masukkan deretan angka ciphertext (pisahkan dengan koma/spasi): ",
                n,
            )

        print(f"\nProses Dekripsi Blok Ciphertext dengan Private Key (d={d}, n={n}):")
        decrypted_ascii = print_batch_mod_exp_tables(
            cipher_list, d, n, "C", "M", ascii_decode=True
        )
        decrypted_text = safe_codes_to_string(decrypted_ascii)

        print("\nHasil Dekripsi Teks:")
        print("  Ciphertext Masuk : " + ", ".join(str(c) for c in cipher_list))
        print("  Kode ASCII Hasil : " + ", ".join(str(m) for m in decrypted_ascii))
        print(f"  Pesan Asli       : {decrypted_text}")
    else:
        print("  [!] Pilihan sub-menu tidak valid.")


def run_full_case_study(keys, last_cipher):
    print("\n========== SIMULASI STUDI KASUS LENGKAP RSA (SESUAI PPT) ==========")
    print("Pilih jenis simulasi siklus lengkap:")
    print("  1. Studi Kasus Alice & Bob - Pesan Teks 7 Tahap + Analisis (Slide 37-49)")
    print("  2. Simulasi & Verifikasi Angka Tunggal M -> C -> M (Slide 22-35)")
    mode = input("Pilihan (1/2): ").strip()

    if mode not in ("1", "2"):
        print("  [!] Pilihan tidak valid.")
        return keys

    active_keys = keys
    if active_keys is not None:
        print(
            f"\nKunci Bob tersedia di memori: p={active_keys['p']}, q={active_keys['q']}, "
            f"Public Key=({active_keys['e']}, {active_keys['n']})"
        )
        reuse = input("Gunakan kunci Bob ini? (y = pakai kunci ini / n = buat kunci baru, default y): ").strip().lower()
        if reuse == "n":
            active_keys = generate_keys(owner_label="Bob / Penerima")
    else:
        print("\nBelum ada kunci di memori. Memulai Tahap 1 & 2 (Pembentukan Kunci Bob)...")
        active_keys = generate_keys(owner_label="Bob / Penerima")

    p = active_keys["p"]
    q = active_keys["q"]
    n = active_keys["n"]
    phi = active_keys["phi"]
    e = active_keys["e"]
    d = active_keys["d"]

    if mode == "2":
        print("\n--- Simulasi Siklus Enkripsi & Dekripsi Angka ---")
        while True:
            m_val = input_int(f"Masukkan pesan awal M (0 <= M < {n}): ")
            if 0 <= m_val < n:
                break
            print(f"  [!] Nilai M harus memenuhi 0 <= M < {n}.")

        print(f"\n[Enkripsi] Memakai Public Key (e, n) = ({e}, {n})")
        c_val = print_single_mod_exp_detail(m_val, e, n, "M", "C")

        print(f"\n[Pengiriman] Ciphertext C = {c_val} dikirim melalui jaringan terbuka.")

        print(f"\n[Dekripsi] Memakai Private Key (d, n) = ({d}, {n})")
        m_dec = print_single_mod_exp_detail(c_val, d, n, "C", "M")
        last_cipher["num"] = (c_val, n)

        cocok = "COCOK (OK)" if m_val == m_dec else "TIDAK COCOK"
        print("\n---------------- TABEL VERIFIKASI HASIL ----------------")
        print(f"  {'Tahap':<18}{'Hitungan':<22}{'Hasil'}")
        print("  " + "-" * 52)
        print(f"  {'Pesan awal M':<18}{'-':<22}{m_val}")
        print(f"  {'Enkripsi':<18}{f'{m_val}^{e} mod {n}':<22}{c_val}")
        print(f"  {'Dekripsi':<18}{f'{c_val}^{d} mod {n}':<22}{m_dec}")
        print(f"  {'Perbandingan':<18}{'M awal dan M hasil':<22}{m_val} = {m_dec} -> {cocok}")
        print(
            f"\n  Alasan matematis: e x d = {e} x {d} = {e * d} === 1 (mod {phi}), "
            f"sehingga (M^{e})^{d} === M (mod {n})."
        )
        return active_keys

    plaintext = input_non_empty_text("\nMasukkan pesan rahasia Alice untuk Bob (contoh: cantik): ")
    ascii_values = [ord(ch) for ch in plaintext]
    invalid = [(ch, code) for ch, code in zip(plaintext, ascii_values) if code >= n]
    if invalid:
        ch, code = invalid[0]
        print(
            f"\n  [!] Modulus n = {n} terlalu kecil untuk karakter '{ch}' (ASCII {code})."
            "\n      Syarat RSA adalah M < n. Silakan buat kunci baru dengan p dan q lebih besar."
        )
        return active_keys

    print("\n==================== RINGKASAN STUDI KASUS ====================")
    print(f"  Pengirim        : Alice (ingin mengirim pesan rahasia)")
    print(f"  Penerima        : Bob (pemilik pasangan kunci RSA)")
    print(f"  Pesan           : {plaintext} ({len(plaintext)} karakter)")
    print(f"  Bilangan Prima  : p = {p} dan q = {q} (dipilih Bob)")
    print(f"  Diketahui Umum  : Public Key Bob ({e}, {n}) dan Ciphertext")
    print(f"  Rahasia Bob     : Private Key ({d}, {n}), p = {p}, q = {q}, phi(n) = {phi}")

    print("\n--- [Tahap 1 & Tahap 2] Key Generation & Pembentukan Kunci Bob ---")
    print(f"  n = {p} x {q} = {n}  |  phi(n) = ({p}-1)x({q}-1) = {phi}")
    print(f"  FPB({e}, {phi}) = 1   |  {e} x {d} = {e * d} === 1 (mod {phi})")
    print(f"  Public Key Bob  : ({e}, {n}) [Disebarkan ke Alice]")
    print(f"  Private Key Bob : ({d}, {n}) [Dirahasiakan Bob]")

    print("\n--- [Tahap 3] Konversi Pesan ke Kode ASCII ---")
    print_ascii_conversion_table(plaintext, ascii_values, n)
    print("  (Satu karakter = satu blok angka M yang dienkripsi)")

    print(f"\n--- [Tahap 4] Enkripsi oleh Alice (Public Key Bob: e={e}, n={n}) ---")
    ciphertext = print_batch_mod_exp_tables(ascii_values, e, n, "M", "C", ascii_decode=False)
    cipher_str = ", ".join(str(c) for c in ciphertext)
    print(f"\n  Hasil Ciphertext Alice: {cipher_str}")
    last_cipher["text"] = (ciphertext, n)

    print("\n--- [Tahap 5] Pengiriman Lewat Jaringan Terbuka ---")
    print(f"  [ALICE] --(mengirim ciphertext)--> [JARINGAN TERBUKA] --> [BOB]")
    print(f"  Yang terlihat oleh Penyadap di jaringan : {cipher_str}")
    print("  Pemetaan tiap blok                      : " + ", ".join(
        f"{safe_code_to_label(code)} -> {c}" for code, c in zip(ascii_values, ciphertext)
    ))
    print(f"  (Tanpa Private Key d = {d}, penyadap tidak dapat mengembalikan angka menjadi huruf)")

    print(f"\n--- [Tahap 6] Dekripsi oleh Bob (Private Key Bob: d={d}, n={n}) ---")
    decrypted_ascii = print_batch_mod_exp_tables(ciphertext, d, n, "C", "M", ascii_decode=True)
    decrypted_text = safe_codes_to_string(decrypted_ascii)
    print(f"\n  Hasil Dekripsi Bob: {' '.join(decrypted_text)} -> \"{decrypted_text}\"")

    print("\n--- [Tahap 7] Hasil Akhir (Satu Siklus Lengkap) ---")
    print(f"  {'Huruf':<10}{'M (ASCII)':<14}{'Enkripsi: C':<16}{'Dekripsi: M':<16}{'Huruf'}")
    print("  " + "-" * 62)
    for m_in, c_val, m_out in zip(ascii_values, ciphertext, decrypted_ascii):
        disp_in = safe_code_to_label(m_in)
        disp_out = safe_code_to_label(m_out)
        print(f"  {disp_in:<10}{m_in:<14}{c_val:<16}{m_out:<16}{disp_out}")

    status_msg = (
        f"BERHASIL - Pesan asli \"{plaintext}\" kembali utuh (OK)"
        if decrypted_text == plaintext
        else "GAGAL - Hasil dekripsi berbeda dengan pesan asli"
    )
    print(f"\n  Status Siklus: {status_msg}")

    print("\n--- Analisis Simulasi ---")
    print(f"  {'Tahap':<18}{'Kunci / Parameter':<26}{'Hasil'}")
    print("  " + "-" * 74)
    print(f"  {'Key generation':<18}{f'p = {p}, q = {q}':<26}{f'n = {n}, phi = {phi}, e = {e}, d = {d}'}")
    print(f"  {'Enkripsi':<18}{f'Public Key ({e}, {n})':<26}{f'{plaintext} -> {cipher_str}'}")
    print(f"  {'Dekripsi':<18}{f'Private Key ({d}, {n})':<26}{f'{cipher_str} -> {decrypted_text}'}")
    print(f"  {'Keamanan':<18}{f'd = {d} dirahasiakan':<26}{'Penyadap tidak dapat membaca pesan'}")
    print(
        f"\n  Kesimpulan Matematis: Berhasil karena e x d = {e} x {d} = {e * d} === 1 (mod {phi}),"
        "\n  sehingga dekripsi mengembalikan pesan asli secara presisi."
    )

    return active_keys


def format_exponent_factors(factors):
    counts = []
    for f in factors:
        if counts and counts[-1][0] == f:
            counts[-1] = (f, counts[-1][1] + 1)
        else:
            counts.append((f, 1))
    parts = []
    for prime_val, cnt in counts:
        if cnt == 1:
            parts.append(str(prime_val))
        else:
            parts.append(f"{prime_val}^{cnt}")
    return " x ".join(parts)


def try_factor_semiprime(n, max_checks=2000000):
    if n < 4:
        return None, 0
    if n % 2 == 0:
        return (2, n // 2), 1
    checks = 0
    divisor = 3
    limit = int_sqrt(n)
    while divisor <= limit:
        checks += 1
        if n % divisor == 0:
            return (divisor, n // divisor), checks
        if checks >= max_checks:
            return None, checks
        divisor += 2
    return None, checks


def run_factorization_and_security(keys, last_cipher):
    print("\n======= FAKTORISASI PRIMA & ANALISIS KEAMANAN RSA (SLIDE 9 & 50) =======")
    print("  1. Faktorisasi Prima Suatu Bilangan (Materi Dasar Teori ke-2 - Slide 9)")
    print("  2. Simulasi Serangan Faktorisasi pada Modulus n Kecil (Slide 50)")
    mode = input("Pilihan (1/2): ").strip()

    if mode == "1":
        while True:
            num = input_int("Masukkan bilangan bulat (>= 2) yang akan difaktorkan: ")
            if num >= 2:
                break
            print("  [!] Masukkan bilangan bulat >= 2.")

        factors, steps = prime_factorization_steps(num)
        print(f"\nLangkah Pembagian Faktor Prima untuk {num}:")
        for current, div, next_val in steps:
            done_note = "  (selesai)" if next_val == 1 else ""
            print(f"  {current} / {div} = {next_val}{done_note}")

        expanded = " x ".join(str(f) for f in factors)
        grouped = format_exponent_factors(factors)
        if len(factors) == 1:
            print(f"\nKesimpulan: {num} adalah bilangan prima (tidak dapat diuraikan lagi).")
        else:
            print(f"\nJadi {num} = {expanded} = {grouped}")

    elif mode == "2":
        print("\n--- Simulasi Cara Penyadap Menyerang RSA dengan Memfaktorkan n ---")
        print("Informasi yang diketahui umum oleh penyadap hanyalah Public Key (e, n).")
        e, n = choose_public_key(keys)

        print(f"\n[1] Data Publik yang Disadap : e = {e}, n = {n}")
        print(f"[2] Mencoba memfaktorkan modulus n = {n} (uji pembagi sampai sqrt({n}) = {int_sqrt(n)})...")
        pair, checks = try_factor_semiprime(n)

        if pair is None:
            if is_prime(n) if n <= 10**12 else False:
                print(f"  [!] n = {n} adalah bilangan prima tunggal, bukan hasil kali p x q.")
            else:
                print(
                    f"  [Aman] Faktorisasi belum ditemukan setelah {checks} percobaan pembagian."
                    "\n  Sesuai Slide 50: makin besar ukuran n (misal RSA 2048-bit / +-617 digit),"
                    "\n  makin mustahil difaktorkan dalam waktu wajar!"
                )
            return

        p_found, q_found = pair
        print(f"    Ditemukan dalam {checks} langkah uji: {n} = {p_found} x {q_found}")
        if p_found == q_found or not (is_prime(p_found) and is_prime(q_found)):
            print(
                f"  [!] Faktor ({p_found}, {q_found}) bukan pasangan dua bilangan prima berbeda "
                "(modulus RSA tidak valid)."
            )
            return

        phi_cracked = (p_found - 1) * (q_found - 1)
        print(f"[3] Menghitung Totient       : phi({n}) = ({p_found} - 1) x ({q_found} - 1) = {phi_cracked}")

        if not (1 < e < phi_cracked) or fpb(e, phi_cracked) != 1:
            print(f"  [!] Eksponen e = {e} tidak relatif prima dengan phi(n) = {phi_cracked}.")
            return

        d_cracked, _, _, _, _ = mod_inverse_with_steps(e, phi_cracked)
        print(f"[4] Membobol Private Key (d) : invers {e} mod {phi_cracked} -> d = {d_cracked}")
        print(f"    Verifikasi               : ({e} x {d_cracked}) mod {phi_cracked} = {(e * d_cracked) % phi_cracked}")
        print(f"    Private Key Terbongkar   : (d, n) = ({d_cracked}, {n})")

        if last_cipher["text"] is not None and last_cipher["text"][1] == n:
            saved_c = last_cipher["text"][0]
            cracked_codes = [mod_exp(c, d_cracked, n) for c in saved_c]
            cracked_text = safe_codes_to_string(cracked_codes)
            print(f"[5] Penyadap mendekripsi ciphertext di jaringan ({', '.join(str(c) for c in saved_c)}):")
            print(f"    Pesan Rahasia Terbaca    : \"{cracked_text}\"")

        print(
            "\nCatatan Keamanan (Slide 50 & 52):"
            f"\n- Modulus contoh kecil seperti n = {n} sangat mudah difaktorkan untuk tujuan belajar."
            "\n- Pada implementasi nyata (HTTPS/TLS, SSH, PGP), RSA memakai kunci >= 2048-bit (+-617 digit)"
            "\n  serta skema padding acak (OAEP) agar aman dari serangan faktorisasi & deterministik."
        )
    else:
        print("  [!] Pilihan sub-menu tidak valid.")


def main():
    keys = None
    show_secret = False
    last_cipher = {"num": None, "text": None}

    while True:
        print("\n================================================================")
        print("   SIMULASI ALGORITMA RSA v2 (SESUAI MATERI PPT KELOMPOK 1)")
        print("================================================================")
        if keys is not None:
            print(f"  Public Key  (e, n) : ({keys['e']}, {keys['n']})  [Diketahui Umum]")
            if show_secret:
                print(
                    f"  Private Key (d, n) : ({keys['d']}, {keys['n']})  "
                    f"[p={keys['p']}, q={keys['q']}, phi(n)={keys['phi']}]"
                )
            else:
                print("  Private Key (d, n) : [DIRAHASIAKAN - Pilih menu 6 untuk lihat]")
        else:
            print("  Status Kunci       : Belum dibuat")
        print("----------------------------------------------------------------")
        print("1. Pembentukan Kunci RSA (Key Generation - Langkah 1 s/d 5)")
        print("2. Enkripsi Mandiri (Pengirim -> memakai Public Key (e, n))")
        print("3. Dekripsi Mandiri (Penerima -> memakai Private Key (d, n))")
        print("4. Simulasi Studi Kasus Lengkap 7 Tahap (Alice, Bob & Penyadap)")
        print("5. Faktorisasi Prima & Simulasi Serangan RSA (Modulus n Kecil)")
        print("6. Tampilkan / Sembunyikan Kunci Rahasia di Header Menu")
        print("0. Keluar")
        print("----------------------------------------------------------------")

        choice = input("Pilih menu (0-6): ").strip()
        if choice == "1":
            keys = generate_keys(owner_label="Pemilik Kunci")
        elif choice == "2":
            run_standalone_encryption(keys, last_cipher)
        elif choice == "3":
            run_standalone_decryption(keys, last_cipher)
        elif choice == "4":
            keys = run_full_case_study(keys, last_cipher)
        elif choice == "5":
            run_factorization_and_security(keys, last_cipher)
        elif choice == "6":
            if keys is None:
                print("  [!] Buat pasangan kunci terlebih dahulu melalui menu 1 atau 4.")
            else:
                show_secret = not show_secret
                state = "DITAMPILKAN" if show_secret else "DISEMBUNYIKAN"
                print(f"  [Info] Detail Private Key sekarang {state} pada header menu.")
        elif choice == "0":
            print("Program selesai. Terima kasih!")
            break
        else:
            print("  [!] Pilihan tidak valid. Silakan pilih angka 0 sampai 6.")


if __name__ == "__main__":
    main()
