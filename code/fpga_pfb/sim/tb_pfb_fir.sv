`timescale 1ns/1ps

`ifndef DUT_MODULE
`define DUT_MODULE pfb_fir_hamming
`endif

`ifndef EXPECTED_FILE
`define EXPECTED_FILE "vectors/expected_hamming.mem"
`endif

module tb_pfb_fir;
    localparam integer INPUT_GROUPS = 768;
    localparam integer EXPECTED_GROUPS = 384;
    localparam integer INPUT_BUS_BITS = 8 * 14;
    localparam integer OUTPUT_BUS_BITS = 8 * 18;

    reg clk = 1'b0;
    reg rst = 1'b1;
    reg in_valid = 1'b0;
    reg signed [INPUT_BUS_BITS-1:0] in_samples = {INPUT_BUS_BITS{1'b0}};
    wire out_valid;
    wire [6:0] out_phase_group;
    wire signed [OUTPUT_BUS_BITS-1:0] out_samples;

    reg [INPUT_BUS_BITS-1:0] input_memory [0:INPUT_GROUPS-1];
    reg [OUTPUT_BUS_BITS-1:0] expected_memory [0:EXPECTED_GROUPS-1];

    integer input_index;
    integer output_index = 0;
    integer errors = 0;

    `DUT_MODULE dut (
        .clk(clk),
        .rst(rst),
        .in_valid(in_valid),
        .in_samples(in_samples),
        .out_valid(out_valid),
        .out_phase_group(out_phase_group),
        .out_samples(out_samples)
    );

    always #5 clk = ~clk;

    initial begin
        $readmemh("vectors/input_samples.mem", input_memory);
        $readmemh(`EXPECTED_FILE, expected_memory);

        repeat (5) @(negedge clk);
        rst <= 1'b0;

        for (input_index = 0; input_index < INPUT_GROUPS; input_index = input_index + 1) begin
            @(negedge clk);
            in_valid <= 1'b1;
            in_samples <= input_memory[input_index];
        end

        @(negedge clk);
        in_valid <= 1'b0;
        in_samples <= {INPUT_BUS_BITS{1'b0}};

        wait (output_index == EXPECTED_GROUPS);
        repeat (5) @(posedge clk);
        if (errors == 0)
            $display("PASS: compared %0d output groups", output_index);
        else
            $display("FAIL: %0d errors across %0d output groups", errors, output_index);
        $finish(errors != 0);
    end

    always @(posedge clk) begin
        #1;
        if (out_valid) begin
            if (output_index >= EXPECTED_GROUPS) begin
                $display("ERROR: unexpected extra output group");
                errors = errors + 1;
            end else begin
                if (out_phase_group !== (output_index % 128)) begin
                    $display(
                        "ERROR: group %0d phase address got %0d expected %0d",
                        output_index,
                        out_phase_group,
                        output_index % 128
                    );
                    errors = errors + 1;
                end
                if (out_samples !== expected_memory[output_index]) begin
                    $display(
                        "ERROR: group %0d data got %h expected %h",
                        output_index,
                        out_samples,
                        expected_memory[output_index]
                    );
                    errors = errors + 1;
                end
            end
            output_index = output_index + 1;
        end
    end

    initial begin
        #200000;
        $display("TIMEOUT: produced %0d of %0d output groups", output_index, EXPECTED_GROUPS);
        $finish(1);
    end
endmodule
