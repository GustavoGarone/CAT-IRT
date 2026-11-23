{
  description = "CAT-IRT: CAT/TAM no ENEM 2023 (Matemática), informação de Fisher vs. entropia";

  inputs.nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";

  outputs = { self, nixpkgs }:
    let
      systems = [ "x86_64-linux" "aarch64-linux" ];
      forAllSystems = f: nixpkgs.lib.genAttrs systems (system: f nixpkgs.legacyPackages.${system});
    in
    {
      devShells = forAllSystems (pkgs:
        let
          rPkgs = with pkgs.rPackages; [
            # Leitura e tratamento dos microdados
            pacman
            data_table
            arrow
            dplyr
            # TRI e testes adaptativos (usados no artigo)
            mirt
            mirtCAT
            # Testes
            testthat
            # Gráficos
            ggplot2
          ];
        in
        {
          default = pkgs.mkShell {
            packages = [
              (pkgs.rWrapper.override { packages = rPkgs; })
              (pkgs.radianWrapper.override { packages = rPkgs; })
              pkgs.duckdb # inspeção rápida dos .parquet
              pkgs.poppler-utils # pdftotext para ler docs/*.pdf
              pkgs.quarto # apresentação (apresentacao/)
            ];
          };
        });
    };
}
