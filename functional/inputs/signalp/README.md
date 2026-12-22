# SignalP 5.0b (optional)

The pipeline runs without SignalP: TargetP 2.0, which is downloaded automatically, also predicts signal peptides.

To add the SignalP column, download the Linux version yourself from https://services.healthtech.dtu.dk/services/SignalP-5.0/ (free for academic users) and put it here, as `signalp-5.0b.Linux.tar.gz` or as the folder `signalp-5.0b/`. `setup.sh` builds `images/signalp.sif` from it and sets `signalp: true`. The licence does not allow sharing the program or the image.
