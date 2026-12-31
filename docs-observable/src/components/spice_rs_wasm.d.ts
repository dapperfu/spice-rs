/* tslint:disable */
/* eslint-disable */

export class SimulationEngine {
    free(): void;
    [Symbol.dispose](): void;
    ac(netlist: string): string;
    dc_op(netlist: string): string;
    dc_sweep(netlist: string): string;
    kdl_extract_params(kdl_src: string): string;
    kdl_to_spice(kdl_src: string): string;
    kdl_to_svg(kdl_src: string): string;
    constructor();
    parse_nodes(netlist: string): string;
    simulate_builder(json_config: string): string;
    simulate_circuit(kdl_src: string): string;
    simulate(netlist: string): string;
    tran(netlist: string): string;
}

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly __wbg_simulationengine_free: (a: number, b: number) => void;
    readonly simulationengine_ac: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_dc_op: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_dc_sweep: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_kdl_extract_params: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_kdl_to_spice: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_kdl_to_svg: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_new: () => number;
    readonly simulationengine_parse_nodes: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_simulate: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_simulate_builder: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_simulate_circuit: (a: number, b: number, c: number) => [number, number, number, number];
    readonly simulationengine_tran: (a: number, b: number, c: number) => [number, number, number, number];
    readonly ferrite_c_logb: (a: number) => number;
    readonly ferrite_c_pow: (a: number, b: number) => number;
    readonly ferrite_c_scalbn: (a: number, b: number) => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;
