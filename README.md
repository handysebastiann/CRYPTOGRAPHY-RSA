# Simulasi Algoritma RSA (Pure Python)

Program CLI interaktif untuk menyimulasikan cara kerja algoritma kriptografi kunci publik **RSA (Rivest–Shamir–Adleman)** secara menyeluruh — mulai dari pembangkitan kunci (*Key Generation*), enkripsi, hingga dekripsi untuk data angka maupun teks ASCII.

Proyek ini dibuat sebagai simulasi pendamping presentasi mata kuliah **Kriptografi (Kelompok 1 — Universitas Dian Nuswantoro)** dengan seluruh parameter (`p`, `q`, `e`, serta pesan) dimasukkan secara dinamis oleh pengguna.

---

## Tech Stack & Karakteristik

- **Bahasa Pemrograman**: Python 3 (diuji pada Python 3.14)
- **Dependensi / Library**: **Tidak ada (`0` statement `import`)** — seluruh algoritma matematika ditulis murni menggunakan sintaks bawaan Python.
- **Antarmuka**: Command-Line Interface (CLI) interaktif.
- **Sifat Data**: 100% dinamis melalui `input()`, tanpa nilai kunci atau pesan statis (*hardcoded*).

---

## Struktur Direktori

```text
RSA/
├── rsa.py      # Script utama simulasi RSA murni
└── README.md   # Dokumentasi proyek dan penjelasan teknis
```

---

## Cara Menggunakan

### 1. Prasyarat
Pastikan **Python 3** sudah terpasang di sistem Anda:

```bash
python3 --version
```

### 2. Menjalankan Program
Masuk ke direktori `RSA/` lalu jalankan `rsa.py`:

```bash
cd RSA
python3 rsa.py
```

### 3. Alur Menu Program
1. **Menu `1` — Pembangkitan Kunci RSA (*Key Generation*)**
   - Masukkan dua bilangan prima berbeda `p` dan `q`.
   - Program menghitung modulus `n = p * q` dan *Euler Totient* `phi(n) = (p - 1) * (q - 1)`.
   - Masukkan *public exponent* `e` dengan syarat `1 < e < phi(n)` dan `GCD(e, phi(n)) = 1`.
   - Program otomatis menghitung *private exponent* `d` serta menampilkan `Public Key (e, n)` dan `Private Key (d, n)`.
2. **Menu `2` — Enkripsi & Dekripsi Angka (`M -> C -> M`)**
   - Masukkan bilangan bulat `M` dengan syarat `0 <= M < n`.
   - Program menampilkan hasil enkripsi `C` dan hasil dekripsi kembali ke `M`.
3. **Menu `3` — Enkripsi & Dekripsi Teks (ASCII per Karakter)**
   - Masukkan pesan teks (setiap karakter harus memiliki kode ASCII `< n`).
   - Program menampilkan tabel per karakter (`Huruf`, `ASCII (M)`, `Ciphertext (C)`, `Dekripsi (M)`, `Hasil`), daftar ciphertext, dan teks hasil dekripsi.

### Contoh Skenario Uji Cepat
Anda dapat mencoba contoh angka berikut saat menjalankan program:
- **Input Kunci**: `p = 17`, `q = 11`, `e = 7`
  - **Hasil Kunci**: `n = 187`, `phi(n) = 160`, `d = 23`, Public Key `(7, 187)`, Private Key `(23, 187)`
- **Uji Angka (Menu `2`)**: `M = 9` -> Ciphertext `C = 70` -> Dekripsi kembali `M = 9`
- **Uji Teks (Menu `3`)**: `cantik` -> Ciphertext `176, 92, 66, 74, 96, 112` -> Hasil dekripsi `cantik`

---

## Penjelasan Teknis Fundamental

### 1. Dasar Matematika RSA
Keamanan RSA bertumpu pada **Trapdoor One-Way Function** dalam teori bilangan: mengalikan dua bilangan prima besar `p` dan `q` untuk membentuk `n = p * q` sangat mudah, sedangkan memfaktorkan `n` kembali menjadi `p` dan `q` tanpa mengetahui kuncinya sangat sulit.

Tahapan matematis yang dijalankan di dalam `rsa.py`:

1. **Modulus & Euler's Totient**
   - `n = p * q`
   - `phi(n) = (p - 1) * (q - 1)`
2. **Syarat Relatif Prima (`GCD`)**
   - Memilih `e` sedemikian sehingga `1 < e < phi(n)` dan `GCD(e, phi(n)) = 1` menggunakan **Algoritma Euclid**.
3. **Invers Modular (`d`)**
   - Menghitung `d` yang memenuhi `(e * d) mod phi(n) = 1` menggunakan **Extended Euclidean Algorithm**.
4. **Enkripsi & Dekripsi**
   - **Enkripsi (Public Key)**: `C = M^e mod n`
   - **Dekripsi (Private Key)**: `M = C^d mod n`
   - Berdasarkan Teorema Euler, karena `e * d ≡ 1 (mod phi(n))`, maka `(M^e)^d ≡ M (mod n)` selama `0 <= M < n`.

### 2. Implementasi Algoritma di `rsa.py`
Karena program tidak menggunakan library apa pun, seluruh primitif numerik diimplementasikan langsung:

| Fungsi | Peran Teknis |
|---|---|
| `is_prime(number)` | Mengecek keprimaan dengan *trial division* hingga `divisor * divisor <= number`. |
| `gcd(a, b)` | Mencari Faktor Persekutuan Terbesar dengan Algoritma Euclid iteratif. |
| `mod_inverse(e, phi)` | Menghitung invers modular `d = e^(-1) mod phi(n)` via Extended Euclidean Algorithm. |
| `mod_exp(base, exponent, modulus)` | Menghitung perpangkatan modular `base^exponent mod modulus` secara efisien menggunakan metode *binary exponentiation* (*square-and-multiply*). |
| `generate_keys()` | Mengelola input `p`, `q`, `e` yang valid serta menampilkan pasangan kunci dan verifikasi `(e * d) mod phi(n) = 1`. |
| `run_number_rsa(e, d, n)` | Menjalankan simulasi enkripsi dan dekripsi untuk satu nilai numerik `M`. |
| `run_text_rsa(e, d, n)` | Mengonversi teks ke nilai ASCII (`ord`), memvalidasi `ord(ch) < n`, lalu mengenkripsi dan mendekripsi tiap karakter. |

### 3. Catatan Keamanan (Pembelajaran vs Produksi)
- Program ini mengimplementasikan **Textbook RSA** dengan bilangan prima kecil agar proses perhitungan mudah dipahami dan diverifikasi secara manual.
- Pada sistem produksi nyata (seperti HTTPS/TLS atau PGP), RSA wajib menggunakan ukuran kunci minimal **2048-bit** serta skema *padding* acak terstandar seperti **RSAES-OAEP** (RFC 8017) untuk mencegah serangan deterministik dan *chosen-ciphertext attack*.
