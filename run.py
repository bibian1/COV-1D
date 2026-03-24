import subprocess

alpha_values = [1, 0.1, 0.01, 0.005, 0.001, 0.0005, 0.0001, 0.00005, 0.00001]
# alpha_values = [6.27666229e-07, 1.04611038e-07, 1.74351730e-08, 2.90586217e-09,
#  4.84310362e-10, 8.07183936e-11, 1.34530656e-11, 2.24217760e-12,
#  3.73696267e-13, 6.22827111e-14]

for i, alpha in enumerate(alpha_values):
    subprocess.run([
        "python", "main.py",
        "--config", "sim_config.json",
        "--sim_id", str(i),
        "--alpha_1", str(alpha)
    ])