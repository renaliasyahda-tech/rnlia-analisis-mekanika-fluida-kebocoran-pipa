# Analisis Kebocoran Pipa — Python

## Cara menjalankan
1. Install Python 3.
2. Buka terminal/Command Prompt pada folder proyek.
3. Jalankan: `pip install -r requirements.txt`
4. Jalankan: `python simulasi_kebocoran.py`

Program membuat folder `hasil_simulasi` yang berisi file CSV dan grafik PNG.

## Isi simulasi
- Model baseline dengan faktor gesekan Darcy konstan.
- Model enhanced dengan faktor gesekan berdasarkan Reynolds dan Colebrook-White.
- Variasi diameter kebocoran 0–5 mm.
- Sensitivitas tekanan suplai, diameter pipa, kekasaran, dan koefisien debit.

## Catatan
Hasil adalah prediksi model steady-state. Belum merupakan validasi eksperimen.
Pada rentang transisi Reynolds 2300–4000, program menggunakan interpolasi
linear sebagai konvensi numerik karena laporan tidak menetapkan korelasi
transisi tertentu.
