module pfb_fir_8lane #(
    parameter COEFF_FILE = "coeffs/hamming_q2_16.mem"
) (
    input  wire                         clk,
    input  wire                         rst,
    input  wire                         in_valid,
    input  wire signed [8*14-1:0]       in_samples,
    output reg                          out_valid,
    output reg        [6:0]             out_phase_group,
    output reg signed [8*18-1:0]        out_samples
);
    localparam integer LANES = 8;
    localparam integer TAPS = 4;
    localparam integer INPUT_BITS = 14;
    localparam integer COEFF_BITS = 18;
    localparam integer PRODUCT_BITS = INPUT_BITS + COEFF_BITS;
    localparam integer SUM1_BITS = PRODUCT_BITS + 1;
    localparam integer ACC_BITS = PRODUCT_BITS + 2;
    localparam integer OUTPUT_BITS = 18;
    localparam integer OUTPUT_SHIFT = 13; // Q1.13 * Q2.16 -> Q2.16
    localparam integer ROUNDED_BITS = ACC_BITS - OUTPUT_SHIFT + 1;
    localparam integer GROUPS_PER_FRAME = 128;
    localparam integer SAMPLE_BUS_BITS = LANES * INPUT_BITS;
    localparam integer COEFF_BUS_BITS = LANES * TAPS * COEFF_BITS;

    reg [6:0] phase_group;
    reg [1:0] frame_bank;
    reg [2:0] completed_frames;

    (* ram_style = "block" *) reg [SAMPLE_BUS_BITS-1:0] sample_mem0 [0:GROUPS_PER_FRAME-1];
    (* ram_style = "block" *) reg [SAMPLE_BUS_BITS-1:0] sample_mem1 [0:GROUPS_PER_FRAME-1];
    (* ram_style = "block" *) reg [SAMPLE_BUS_BITS-1:0] sample_mem2 [0:GROUPS_PER_FRAME-1];
    (* ram_style = "block" *) reg [SAMPLE_BUS_BITS-1:0] sample_mem3 [0:GROUPS_PER_FRAME-1];

    reg [SAMPLE_BUS_BITS-1:0] mem0_q;
    reg [SAMPLE_BUS_BITS-1:0] mem1_q;
    reg [SAMPLE_BUS_BITS-1:0] mem2_q;
    reg [SAMPLE_BUS_BITS-1:0] mem3_q;

    (* ram_style = "block" *) reg [COEFF_BUS_BITS-1:0] coefficient_rom [0:GROUPS_PER_FRAME-1];
    reg [COEFF_BUS_BITS-1:0] coefficients_q;

    reg [SAMPLE_BUS_BITS-1:0] current_samples_q;
    reg [1:0] bank_q;
    reg [6:0] phase_group_q;
    reg valid_q;

    reg [SAMPLE_BUS_BITS-1:0] age3_samples;
    reg [SAMPLE_BUS_BITS-1:0] age2_samples;
    reg [SAMPLE_BUS_BITS-1:0] age1_samples;

    reg [SAMPLE_BUS_BITS-1:0] tap0_samples_q;
    reg [SAMPLE_BUS_BITS-1:0] tap1_samples_q;
    reg [SAMPLE_BUS_BITS-1:0] tap2_samples_q;
    reg [SAMPLE_BUS_BITS-1:0] tap3_samples_q;
    reg [COEFF_BUS_BITS-1:0] coefficients_multiply_q;
    reg valid_operands;
    reg [6:0] phase_group_operands;

    reg signed [PRODUCT_BITS-1:0] products [0:LANES-1][0:TAPS-1];
    reg signed [SUM1_BITS-1:0] sum01 [0:LANES-1];
    reg signed [SUM1_BITS-1:0] sum23 [0:LANES-1];
    reg signed [ACC_BITS-1:0] accumulator [0:LANES-1];
    reg signed [ROUNDED_BITS-1:0] rounded_value [0:LANES-1];

    reg valid_products;
    reg valid_sum1;
    reg valid_accumulator;
    reg valid_rounded;
    reg [6:0] phase_group_products;
    reg [6:0] phase_group_sum1;
    reg [6:0] phase_group_accumulator;
    reg [6:0] phase_group_rounded;

    integer lane;

    initial begin
        $readmemh(COEFF_FILE, coefficient_rom);
    end

    always @(posedge clk) begin
        if (in_valid) begin
            if (frame_bank == 2'd0)
                sample_mem0[phase_group] <= in_samples;
            else
                mem0_q <= sample_mem0[phase_group];
        end
    end

    always @(posedge clk) begin
        if (in_valid) begin
            if (frame_bank == 2'd1)
                sample_mem1[phase_group] <= in_samples;
            else
                mem1_q <= sample_mem1[phase_group];
        end
    end

    always @(posedge clk) begin
        if (in_valid) begin
            if (frame_bank == 2'd2)
                sample_mem2[phase_group] <= in_samples;
            else
                mem2_q <= sample_mem2[phase_group];
        end
    end

    always @(posedge clk) begin
        if (in_valid) begin
            if (frame_bank == 2'd3)
                sample_mem3[phase_group] <= in_samples;
            else
                mem3_q <= sample_mem3[phase_group];
        end
    end

    always @* begin
        case (bank_q)
            2'd0: begin
                age3_samples = mem1_q;
                age2_samples = mem2_q;
                age1_samples = mem3_q;
            end
            2'd1: begin
                age3_samples = mem2_q;
                age2_samples = mem3_q;
                age1_samples = mem0_q;
            end
            2'd2: begin
                age3_samples = mem3_q;
                age2_samples = mem0_q;
                age1_samples = mem1_q;
            end
            default: begin
                age3_samples = mem0_q;
                age2_samples = mem1_q;
                age1_samples = mem2_q;
            end
        endcase
    end

    function automatic signed [OUTPUT_BITS-1:0] saturate_output;
        input signed [ROUNDED_BITS-1:0] value;
        begin
            if (value > ((1 <<< (OUTPUT_BITS-1)) - 1))
                saturate_output = {1'b0, {(OUTPUT_BITS-1){1'b1}}};
            else if (value < -(1 <<< (OUTPUT_BITS-1)))
                saturate_output = {1'b1, {(OUTPUT_BITS-1){1'b0}}};
            else
                saturate_output = value[OUTPUT_BITS-1:0];
        end
    endfunction

    always @(posedge clk) begin
        if (rst) begin
            phase_group <= 7'd0;
            frame_bank <= 2'd0;
            completed_frames <= 3'd0;
            current_samples_q <= {SAMPLE_BUS_BITS{1'b0}};
            coefficients_q <= {COEFF_BUS_BITS{1'b0}};
            bank_q <= 2'd0;
            phase_group_q <= 7'd0;
            valid_q <= 1'b0;
            tap0_samples_q <= {SAMPLE_BUS_BITS{1'b0}};
            tap1_samples_q <= {SAMPLE_BUS_BITS{1'b0}};
            tap2_samples_q <= {SAMPLE_BUS_BITS{1'b0}};
            tap3_samples_q <= {SAMPLE_BUS_BITS{1'b0}};
            coefficients_multiply_q <= {COEFF_BUS_BITS{1'b0}};
            valid_operands <= 1'b0;
            phase_group_operands <= 7'd0;
            valid_products <= 1'b0;
            valid_sum1 <= 1'b0;
            valid_accumulator <= 1'b0;
            valid_rounded <= 1'b0;
            phase_group_rounded <= 7'd0;
            out_valid <= 1'b0;
            out_phase_group <= 7'd0;
            out_samples <= {(LANES*OUTPUT_BITS){1'b0}};
        end else begin
            valid_q <= 1'b0;
            if (in_valid) begin
                current_samples_q <= in_samples;
                coefficients_q <= coefficient_rom[phase_group];
                bank_q <= frame_bank;
                phase_group_q <= phase_group;
                valid_q <= (completed_frames >= 3);

                if (phase_group == GROUPS_PER_FRAME-1) begin
                    phase_group <= 7'd0;
                    frame_bank <= frame_bank + 2'd1;
                    if (completed_frames < 3)
                        completed_frames <= completed_frames + 3'd1;
                end else begin
                    phase_group <= phase_group + 7'd1;
                end
            end

            valid_operands <= valid_q;
            phase_group_operands <= phase_group_q;
            tap0_samples_q <= age3_samples;
            tap1_samples_q <= age2_samples;
            tap2_samples_q <= age1_samples;
            tap3_samples_q <= current_samples_q;
            coefficients_multiply_q <= coefficients_q;

            valid_products <= valid_operands;
            phase_group_products <= phase_group_operands;
            for (lane = 0; lane < LANES; lane = lane + 1) begin
                products[lane][0] <=
                    $signed(tap0_samples_q[lane*INPUT_BITS +: INPUT_BITS]) *
                    $signed(coefficients_multiply_q[(lane*TAPS+0)*COEFF_BITS +: COEFF_BITS]);
                products[lane][1] <=
                    $signed(tap1_samples_q[lane*INPUT_BITS +: INPUT_BITS]) *
                    $signed(coefficients_multiply_q[(lane*TAPS+1)*COEFF_BITS +: COEFF_BITS]);
                products[lane][2] <=
                    $signed(tap2_samples_q[lane*INPUT_BITS +: INPUT_BITS]) *
                    $signed(coefficients_multiply_q[(lane*TAPS+2)*COEFF_BITS +: COEFF_BITS]);
                products[lane][3] <=
                    $signed(tap3_samples_q[lane*INPUT_BITS +: INPUT_BITS]) *
                    $signed(coefficients_multiply_q[(lane*TAPS+3)*COEFF_BITS +: COEFF_BITS]);
            end

            valid_sum1 <= valid_products;
            phase_group_sum1 <= phase_group_products;
            for (lane = 0; lane < LANES; lane = lane + 1) begin
                sum01[lane] <=
                    {products[lane][0][PRODUCT_BITS-1], products[lane][0]} +
                    {products[lane][1][PRODUCT_BITS-1], products[lane][1]};
                sum23[lane] <=
                    {products[lane][2][PRODUCT_BITS-1], products[lane][2]} +
                    {products[lane][3][PRODUCT_BITS-1], products[lane][3]};
            end

            valid_accumulator <= valid_sum1;
            phase_group_accumulator <= phase_group_sum1;
            for (lane = 0; lane < LANES; lane = lane + 1) begin
                accumulator[lane] <=
                    {sum01[lane][SUM1_BITS-1], sum01[lane]} +
                    {sum23[lane][SUM1_BITS-1], sum23[lane]};
            end

            valid_rounded <= valid_accumulator;
            phase_group_rounded <= phase_group_accumulator;
            for (lane = 0; lane < LANES; lane = lane + 1) begin
                if (accumulator[lane] >= 0)
                    rounded_value[lane] <=
                        ($signed(accumulator[lane]) + (1 <<< (OUTPUT_SHIFT-1))) >>> OUTPUT_SHIFT;
                else
                    rounded_value[lane] <=
                        ($signed(accumulator[lane]) + ((1 <<< (OUTPUT_SHIFT-1)) - 1)) >>> OUTPUT_SHIFT;
            end

            out_valid <= valid_rounded;
            out_phase_group <= phase_group_rounded;
            for (lane = 0; lane < LANES; lane = lane + 1)
                out_samples[lane*OUTPUT_BITS +: OUTPUT_BITS] <=
                    saturate_output(rounded_value[lane]);
        end
    end
endmodule
