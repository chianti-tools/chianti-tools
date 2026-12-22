# Gnat & Ferland ion-by-ion cooling

Original files from the supplied Athena++ superwind atomic archive (`cooling/`),
retained byte-for-byte. Gnat, O. & Ferland, G. J. 2012, ApJS 199, 20,
[doi:10.1088/0067-0049/199/1/20](https://doi.org/10.1088/0067-0049/199/1/20).
See the original `ReadMe` for the elemental file map and abundance references.
The coefficient units are erg cm^3 s^-1 (the original ReadMe's coefficient
unit text is inconsistent with its stated volumetric expression).
Each numerical row: T [K], Z+1 ionic coefficients ordered neutral to bare,
then the elemental CIE coefficient. No abundance factor is applied to the
individual ionic coefficients. The CIE column is diagnostic only.

Cloudy 10.00 low-density optically thin electron kinetic cooling includes
collisional excitation, collisional ionization, recombination kinetic loss
(excluding ionization-potential radiation), and thermal bremsstrahlung.
Do not add overlapping CHIANTI/continuum losses. This is a mixed atomic-model
approximation when paired with modern CHIANTI fractions. No density-dependent,
neutral collision, molecular, dust or external PIE validation is implied.

`rt.GnatFerlandCooling` uses positive log-log interpolation of the printed
nodes, exact at nodes. Strict default bounds 10^4–10^8 K; `outside="superwind"`
explicitly holds the lowest coefficient fixed and scales the highest as
sqrt(T/Tmax), marked outside the table. Not physically qualified extrapolation.
Original hashes (private development archive): `qualification/rt/m12_5a_atomic_sha256.json`.
Original numerical files and ReadMe are restored; redistribution review remains pending.

## Inventory preservation (D5e.5d)

Original numerical and source files, descriptions, and historical qualifications remain unchanged. This documentation update does not expand the data validity or resolve redistribution permissions.

## Direct-file SHA-256 inventory

```text
0e9cb6cec039b56b2838afcfd251a6b84faeed2a1f33fdef3d1d5c623211601b  ReadMe
630f8fc1e658e26a62cf85794875031b07793b64f72239a1b7e0210477736829  datafile1A.txt
8882a850f87e5c1bd91c2b82d787df6aa10f6b0ba730504a72babaed8e151e3d  datafile1AA.txt
1a94fe81ef80d8d2824422c71a538ba383e54d8375be263cd849144b704b30f5  datafile1AB.txt
b0caa3b2847ef5bfb5db5c378bddd3675e68c205b3f3f9de06d87e67285103e3  datafile1AC.txt
3a8fdc927a3a460132df1d03dd9aaf8bd9b1cb0b744404d431ca4ce665dccf93  datafile1AD.txt
9889c5163bcbf55b7c24cff31a9cfbe06120aae50ded665ab37da3a2f2c23097  datafile1B.txt
6a9f36d7699287f5fbacb502711a6e5ce4004c05cf83b28783b7dc1a1adb79d5  datafile1C.txt
d9e52939f42288ea94f52cd6646d305338dfeb040c9f6f9c4c294ff78e449f28  datafile1D.txt
4117b19a6be265a492cdc4fba9393614f793e00bd440e882bd8dd23717da6aa7  datafile1E.txt
c44bcf1694ec56b10e39c42306667ca30f2fbcd2f77d5c698e7004d2be8f7e53  datafile1F.txt
1e6db32cb5121d858e0bffc38c27983a6cc7c66b85348258fa456be0ceb39dff  datafile1G.txt
9281e9c3bed00ea86a3065fcbcd1b9120c191d331dd0f13cb14c8d95f20e3165  datafile1H.txt
677943ab6de81d75c6ac39a5e341be34fe69a22311e92abe0c76832807577af9  datafile1I.txt
88f3e8f5ca9f168c9ff589e7e921251f15ca0bf451e9a852c38ed0dfbdf1ca5d  datafile1J.txt
1092bf32d3122aa71a0334c2bb2b6cde3f772eded02fad870d892ea32b9e061d  datafile1K.txt
36568407b165320514db1da31edeff9f4209f83dee6c30293f6a4818976d409c  datafile1L.txt
80ab009c7ea8c7ad57a80cd3c2af6da2311ab08506ee3b49f3d7311999aa1f7a  datafile1M.txt
426c7e44d8631fbf9fbe2c5ee89a8153cf89f2f0e8303d48c944995dbce46284  datafile1N.txt
a1c3923937ae7e099256d0da0c22344f6f3bc563cd748dda754fd80bfed4e30a  datafile1O.txt
f2159a3be8be157011808ebd81552b61cc6dc3b76289fdaffc46f74dddd399ad  datafile1P.txt
089cc9b13e35d3e9d61c6cc7de0291baccb68a572d51f7131ea9d7c8ed6990e7  datafile1Q.txt
6edc6133d9d22b8ea151927a70e4e4a3b37eaaac795820f523d2adbe799a2da0  datafile1R.txt
35551c778435b9dddd67dcb94e0639d68da467b3771d04f349437a9bcbd26434  datafile1S.txt
03a12ed8b4c2af4507cd27f0a3f610c78dd66a10db29756933fa2dac55125c5c  datafile1T.txt
9636e613253082d80f0c1c8365bd43443f78fd7e9346534e325272f3fc21f3d4  datafile1U.txt
2682471ce14c3473b2c16650c2b24f69e7436b46afa001da3bf51109f64762e8  datafile1V.txt
73f7b5dbcecaeeb084c37a85fcfa2b4daa4a34f12b2ed64684b7a243bb53ba52  datafile1W.txt
9208c0f12c0012f9ae3dc5a3bc69a51f6975b04f3805c636436067a6fdf485fb  datafile1X.txt
158bdc1eae512f5a128a2083d72813504766097f5c6c62851f144ae264c12796  datafile1Y.txt
8fbab3ff116d05209afab7d3788e89e7ee20ce9825aabf82ecbe03f5ccf57d15  datafile1Z.txt
```
