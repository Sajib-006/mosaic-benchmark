# FREEZE v217 (2026-11-12)

Fixed before any r_* set is built: task list (docs/mech_v217/task_list_v217_a1.json, 23 tasks: driver 10, epigenetic 5, expression 8), class map (docs/mech_v217/class_map_v217.json: driver ENET, epigenetic L2C, expression MRNA), pass bar (one-sided class-shuffle p below 0.01 on the new tasks alone, 100,000 shuffles, seed 2026), rows (LE, ENET, XGB, MRNA, L2C), folds 0 to 9, metric macro-F1, device cuda (falcon A30) for the simple rows.
Prereg: docs/PREREG_v217_mechanism_panel.md sections 1 to 10 (amendment 1 committed as 2a60820).

Script sha256:
- 5cb4671dd2397437f8776d95be4ade89a9b5334a5261698898379adf043e8d41  scripts/check_labels_v217.py
- f2e4a8a34d015b658e6aea42f5a5c68cfe8e3de77a8c894da1c34fea2b4d055d  scripts/check_labels_v217_a1.py
- a12c36b2d312730e25f3cf53f671ebae2c1145242a45bdd072f3a23899a3a23b  scripts/fill_v217.py
- 5fc1ddfec98a9393fb093b4e5f8aa40f099e23890cf79f7dedf14a4b6cecb78d  scripts/fill_v217_a1.py
- 3b66b1cc6ca5cf3ea5d47e366b33ce0510340c3d1ef120db84497c0f5f97564a  scripts/map_v217.py
- ca69ae36544f3240c9838d0ffdeb0bac31cab376691baee41086568a4d56da62  scripts/mech_score_v217.py
- 4d9a3118d12744da0efe3970c73eaa103a90d523e8a28e895a091283c97df48f  scripts/build_mech_v217.py
- da8b3f3885c33f22699df1bde2134065e33b7bec36b61ff66c837dceae441a96  docs/mech_v217/task_list_v217_a1.json
- 0c4cf171300af6e6fcde399e4dc88b396ccf98fdf7721c86163e74aae528d0d0  docs/mech_v217/class_map_v217.json

Freeze commit hash: 457d569 (Deepmed2 repo)
