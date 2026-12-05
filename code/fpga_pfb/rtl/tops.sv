module pfb_fir_hamming (
    input  wire                   clk,
    input  wire                   rst,
    input  wire                   in_valid,
    input  wire signed [8*14-1:0] in_samples,
    output wire                   out_valid,
    output wire [6:0]             out_phase_group,
    output wire signed [8*18-1:0] out_samples
);
    pfb_fir_8lane #(
        .COEFF_FILE("coeffs/hamming_q2_16.mem")
    ) implementation (
        .clk(clk),
        .rst(rst),
        .in_valid(in_valid),
        .in_samples(in_samples),
        .out_valid(out_valid),
        .out_phase_group(out_phase_group),
        .out_samples(out_samples)
    );
endmodule

module pfb_fir_hann (
    input wire clk, rst, in_valid,
    input wire signed [8*14-1:0] in_samples,
    output wire out_valid,
    output wire [6:0] out_phase_group,
    output wire signed [8*18-1:0] out_samples
);
    pfb_fir_8lane #(.COEFF_FILE("coeffs/hann_q2_16.mem")) implementation (.*);
endmodule

module pfb_fir_chebwin60 (
    input  wire                   clk,
    input  wire                   rst,
    input  wire                   in_valid,
    input  wire signed [8*14-1:0] in_samples,
    output wire                   out_valid,
    output wire [6:0]             out_phase_group,
    output wire signed [8*18-1:0] out_samples
);
    pfb_fir_8lane #(
        .COEFF_FILE("coeffs/chebwin60_q2_16.mem")
    ) implementation (
        .clk(clk),
        .rst(rst),
        .in_valid(in_valid),
        .in_samples(in_samples),
        .out_valid(out_valid),
        .out_phase_group(out_phase_group),
        .out_samples(out_samples)
    );
endmodule
