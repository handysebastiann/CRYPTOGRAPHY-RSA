def is_prime(number):
    if number < 2:
        return False
    if number == 2:
        return True
    if number % 2 == 0:
        return False
    divisor = 3
    while divisor * divisor <= number:
        if number % divisor == 0:
            return False
        divisor += 2
    return True


def gcd(a, b):
    while b != 0:
        a, b = b, a % b
    return a


def mod_inverse(e, phi):
    old_r, r = phi, e
    old_t, t = 0, 1
    while r != 0:
        quotient = old_r // r
        old_r, r = r, old_r - quotient * r
        old_t, t = t, old_t - quotient * t
    return old_t % phi


def mod_exp(base, exponent, modulus):
    result = 1
    base = base % modulus
    while exponent > 0:
        if exponent % 2 == 1:
            result = (result * base) % modulus
        exponent //= 2
        base = (base * base) % modulus
    return result


def input_int(prompt):
    while True:
        raw_value = input(prompt).strip()
        try:
            return int(raw_value)
        except ValueError:
            print("Input harus berupa bilangan bulat. Coba lagi.")


def input_prime(prompt):
    while True:
        candidate = input_int(prompt)
        if is_prime(candidate):
            return candidate
        print(f"{candidate} bukan bilangan prima. Masukkan bilangan prima.")


def input_non_empty_text(prompt):
    while True:
        text = input(prompt)
        if text:
            return text
        print("Pesan tidak boleh kosong.")


def generate_keys():
    print("\n--- Pembangkitan Kunci RSA (Key Generation) ---")
    while True:
        p = input_prime("Masukkan bilangan prima pertama (p): ")
        q = input_prime("Masukkan bilangan prima kedua (q): ")
        if p == q:
            print("Nilai p dan q harus berbeda.")
            continue
        n = p * q
        phi = (p - 1) * (q - 1)
        if phi <= 2:
            print("Hasil phi(n) terlalu kecil. Pilih prima yang lebih besar.")
            continue
        break

    print(f"Modulus n = p x q = {p} x {q} = {n}")
    print(f"Euler Totient phi(n) = ({p} - 1) x ({q} - 1) = {phi}")

    while True:
        e = input_int(f"Masukkan public exponent e (1 < e < {phi}, gcd(e, {phi}) = 1): ")
        if not (1 < e < phi):
            print(f"Nilai e harus memenuhi 1 < e < {phi}.")
            continue
        divisor = gcd(e, phi)
        if divisor != 1:
            print(f"GCD({e}, {phi}) = {divisor}, tidak relatif prima. Pilih e lain.")
            continue
        break

    d = mod_inverse(e, phi)
    check = (e * d) % phi

    print("\nHasil Pembangkitan Kunci:")
    print(f"p             = {p}")
    print(f"q             = {q}")
    print(f"n             = {n}")
    print(f"phi(n)        = {phi}")
    print(f"e             = {e}")
    print(f"d             = {d}")
    print(f"Verifikasi    = ({e} x {d}) mod {phi} = {check}")
    print(f"Public Key    = ({e}, {n})")
    print(f"Private Key   = ({d}, {n})")
    return e, d, n


def run_number_rsa(e, d, n):
    print("\n--- Simulasi Enkripsi & Dekripsi Angka RSA ---")
    while True:
        plaintext_num = input_int(f"Masukkan angka plaintext M (0 <= M < {n}): ")
        if 0 <= plaintext_num < n:
            break
        print(f"Nilai M harus memenuhi 0 <= M < {n}.")

    ciphertext_num = mod_exp(plaintext_num, e, n)
    decrypted_num = mod_exp(ciphertext_num, d, n)

    print(f"\nPublic Key (e, n)  : ({e}, {n})")
    print(f"Private Key (d, n) : ({d}, {n})")
    print(f"Plaintext (M)      : {plaintext_num}")
    print(f"Enkripsi           : C = {plaintext_num}^{e} mod {n} = {ciphertext_num}")
    print(f"Dekripsi           : M = {ciphertext_num}^{d} mod {n} = {decrypted_num}")
    if decrypted_num == plaintext_num:
        print("Status             : BERHASIL (Plaintext kembali seperti semula)")
    else:
        print("Status             : GAGAL (Hasil dekripsi tidak cocok)")


def run_text_rsa(e, d, n):
    print("\n--- Simulasi Enkripsi & Dekripsi Teks RSA ---")
    plaintext = input_non_empty_text("Masukkan pesan teks yang akan dienkripsi: ")
    ascii_values = [ord(ch) for ch in plaintext]

    invalid_chars = [(ch, code) for ch, code in zip(plaintext, ascii_values) if code >= n]
    if invalid_chars:
        ch, code = invalid_chars[0]
        print(
            f"Modulus n = {n} terlalu kecil untuk karakter '{ch}' (ASCII {code}). "
            "Buat ulang kunci dengan p dan q yang lebih besar."
        )
        return

    ciphertext = [mod_exp(m, e, n) for m in ascii_values]
    decrypted_ascii = [mod_exp(c, d, n) for c in ciphertext]
    decrypted_text = "".join(chr(m) for m in decrypted_ascii)

    print(f"\nMenggunakan Public Key ({e}, {n}) dan Private Key ({d}, {n}):")
    print(f"{'Huruf':<8}{'ASCII (M)':<12}{'Ciphertext (C)':<18}{'Dekripsi (M)':<15}{'Hasil'}")
    for ch, m_val, c_val, d_val in zip(plaintext, ascii_values, ciphertext, decrypted_ascii):
        print(f"{ch:<8}{m_val:<12}{c_val:<18}{d_val:<15}{chr(d_val)}")

    print("\nCiphertext    :", ", ".join(str(c) for c in ciphertext))
    print("Hasil Dekripsi:", decrypted_text)


def main():
    keys = None
    while True:
        print("\n=== Simulasi Algoritma RSA ===")
        if keys is not None:
            print(f"Kunci Aktif -> Public Key: ({keys[0]}, {keys[2]}) | Private Key: ({keys[1]}, {keys[2]})")
        else:
            print("Kunci Aktif -> Belum dibuat")
        print("1. Pembangkitan Kunci RSA (Key Generation)")
        print("2. Enkripsi & Dekripsi Angka (M -> C -> M)")
        print("3. Enkripsi & Dekripsi Teks (ASCII per Karakter)")
        print("0. Keluar")

        choice = input("Pilih menu: ").strip()
        if choice == "1":
            keys = generate_keys()
        elif choice == "2":
            if keys is None:
                print("Buat kunci terlebih dahulu melalui menu 1.")
                continue
            run_number_rsa(keys[0], keys[1], keys[2])
        elif choice == "3":
            if keys is None:
                print("Buat kunci terlebih dahulu melalui menu 1.")
                continue
            run_text_rsa(keys[0], keys[1], keys[2])
        elif choice == "0":
            print("Program selesai.")
            break
        else:
            print("Pilihan tidak valid. Silakan pilih 0 sampai 3.")


if __name__ == "__main__":
    main()
