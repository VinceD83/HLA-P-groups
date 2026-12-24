# HLA Two-Field P-Groups (HATS & WHO)

Struttura pulita per GitHub Pages + GitHub Actions:

- `index.html` — interfaccia web con filtri, export, sierotipo HATS essenziale e dettagli espandibili con spiegazioni dei qualifier.
- `scripts/build_hats_2field.py` — genera `data/hats_2field.json` combinando gli output di `kosoegawa/HATS` (quando presenti) e i file WMDA di `ANHIG/IMGTHLA`.
- `.github/workflows/sync-hats.yml` — aggiornamento automatico mensile e manuale (`workflow_dispatch`) senza `upload-artifact@v4`.
- `data/hats_2field.json` — file iniziale valido così il sito non va mai in errore 404 al primo deploy.
