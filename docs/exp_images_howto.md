# Sending the experimental plume images (ps-Ti)
1. Put all raw images (16-bit TIFF preferred; no JPEG, no colour maps) in one folder.
2. Fill `docs/exp_metadata_template.csv`, one row per image:
   - **file:** the file name;
   - **P_mW:** average power;
   - **n:** pulse number on the same spot (1 = first pulse);
   - **delay_ns:** delay of the gate after the laser pulse;
   - **gate_ns:** gate width;
   - **gain:** relative intensifier gain, the same scale for all images (1 if never changed);
   - **um_per_px:** scale;
   - **background_file:** a dark/background frame with the same settings (optional).
   - Also send, if possible: the filter band, where the focus plane sits (on the spot axis?), and whether each image is a single shot at pulse n or accumulated over pulses.
3. Claude ingests them with `lipsim.pipeline.nseries.ingest` into `data/exp_psTi/<set>/`.
   - That folder is **git-ignored**: the repository is public, and unpublished data never enter it.
   - Only SHA-256 hashes are recorded. The pixels stay unviewed until unblinding is declared (PREREG_psTi §0, A6).
4. **Surface data** (not blinded; wanted as soon as possible): after n = 1, 2, 5, 10 pulses:
   - 1030 nm reflectance;
   - crater depth profile;
   - SEM/AFM of the LIPSS (period, depth, orientation relative to the polarisation).
