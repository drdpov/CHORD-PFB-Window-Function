PYTHON ?= python
IVERILOG ?= iverilog
VVP ?= vvp
YOSYS ?= yosys
NEXTPNR ?= nextpnr-ecp5

RTL = rtl/pfb_fir_8lane.sv rtl/tops.sv
DEVICE_ARGS = --85k --package CABGA381 --speed 6

.PHONY: all assets sim synth pnr timing-sweep clean

all: assets sim synth pnr

assets:
	$(PYTHON) scripts/generate_assets.py

sim: assets
	mkdir -p build
	$(IVERILOG) -g2012 -s tb_pfb_fir -o build/sim_hamming \
		-DDUT_MODULE=pfb_fir_hamming \
		'-DEXPECTED_FILE="vectors/expected_hamming.mem"' \
		$(RTL) sim/tb_pfb_fir.sv
	$(VVP) build/sim_hamming
	$(IVERILOG) -g2012 -s tb_pfb_fir -o build/sim_chebwin60 \
		-DDUT_MODULE=pfb_fir_chebwin60 \
		'-DEXPECTED_FILE="vectors/expected_chebwin60.mem"' \
		$(RTL) sim/tb_pfb_fir.sv
	$(VVP) build/sim_chebwin60
	$(IVERILOG) -g2012 -s tb_pfb_fir -o build/sim_hann \
		-DDUT_MODULE=pfb_fir_hann '-DEXPECTED_FILE="vectors/expected_hann.mem"' \
		$(RTL) sim/tb_pfb_fir.sv
	$(VVP) build/sim_hann

synth: assets
	mkdir -p build/hamming build/chebwin60 build/hann
	$(YOSYS) -l build/hann/yosys.log -p \
		'read_verilog -sv $(RTL); synth_ecp5 -top pfb_fir_hann -json build/hann/pfb_fir_hann.json'
	$(YOSYS) -l build/hamming/yosys.log -p \
		'read_verilog -sv $(RTL); synth_ecp5 -top pfb_fir_hamming -json build/hamming/pfb_fir_hamming.json'
	$(YOSYS) -l build/chebwin60/yosys.log -p \
		'read_verilog -sv $(RTL); synth_ecp5 -top pfb_fir_chebwin60 -json build/chebwin60/pfb_fir_chebwin60.json'

pnr: synth
	$(NEXTPNR) $(DEVICE_ARGS) --json build/hann/pfb_fir_hann.json \
		--freq 100 --seed 4 --report build/hann/nextpnr_100mhz.json
	$(NEXTPNR) $(DEVICE_ARGS) \
		--json build/hamming/pfb_fir_hamming.json \
		--textcfg build/hamming/pfb_fir_hamming_100mhz.config \
		--freq 100 --seed 4 --report build/hamming/nextpnr_100mhz.json
	$(NEXTPNR) $(DEVICE_ARGS) \
		--json build/chebwin60/pfb_fir_chebwin60.json \
		--textcfg build/chebwin60/pfb_fir_chebwin60_100mhz.config \
		--freq 100 --seed 5 --report build/chebwin60/nextpnr_100mhz.json

timing-sweep: synth
	$(PYTHON) scripts/timing_sweep.py

clean:
	rm -rf build/*
