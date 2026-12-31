module engineering_design(input wire a, input wire b, input wire c, output wire y);
  wire n1;
  assign n1 = (a & b);
  assign y = (n1 | c);
endmodule
