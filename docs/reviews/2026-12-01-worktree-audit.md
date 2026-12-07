# GeneGalleon 0.8.513 作業ツリー監査

対象は `main` の `3bb41ea4` と、開始時に存在した変更済み53ファイル・未追跡7ファイル。ローカルに記録された `origin/main` との関係は、この時点で手元が9コミット先行、245コミット遅延だった。

## 0.8.624への反映

GitHubの `main`（`be61fff5`、0.8.623）に監査の差分を適用した。IQ-TREEの支持値、MUL-treeのファイル名、凡例と出力ガードの修正はすでにその履歴に含まれていた。

- CSUBSTの群内上限は、Kごと・オルソグループごとに `OCNany2spe` の降順で適用する。同点時は枝IDの昇順で選ぶ。正の群内上限を指定した結果は、以前の等間隔抽出と区別して保存する。[設定と選択順序](../configuration-and-common-parameters.md#candidate-limits-in-csubst-sites)
- `dev check runtime` にpytestの対象やフィルターを指定すると、主テストとマニフェスト上の追加ケースに一度だけ適用する。続いてR検査を実行する。[テストの実行方法](../development-and-tests.md)
- 下表の36件のうち、参照・公開を確認できなかったPython関数14件を削除した。フォーマッター経由で公開されるPython関数3件、外部からsourceできるシェル関数18件、GOのR関数1件は保持した。GOの既定方式は `event`。過去のベンチマークも保管を継続する。
- ARM64版GeneRaxの再検証条件をビルド文書に記録した。共有利用時の `VERSION` の読み取り権は各チェックアウトの管理者が設定できる。[GeneRaxの検証条件](../container-build-and-runtime.md#one-command-build-localpublic-selectable)
- 最新の `main` でHGTの一括描画CLIが `--help` を入力ディレクトリとして開こうとしていた。位置引数を引数パーサーで扱い、ヘルプ表示と入力不足時の処理を修正した。

### 0.8.624の検証

Linux arm64のDockerイメージ（`e9bce943bc91`）でsmoke 13件、静的テスト331件、ダウンロード・形質処理72件、指定したruntimeの100件とR検査20コマンドが合格した。PDFとSVGは実ファイルを読み戻した。fastは9,156件とサブテスト20件が合格し、HGTのヘルプ表示で1件失敗した。修正後、そのケースと通常・ZIP入力でHGT描画を再開する2件が同じイメージで合格した。macOSではBash 5でlint・設定照合、ShellCheck、Actions検査、検証ランナーと開発ツールの73件が合格した。SIFはこのホストで実行していない。

## 当初の作業ツリーで修正した不具合と削除したコード

| 対象 | 観察した問題と修正 |
| --- | --- |
| IQ-TREEの枝支持値 | 無標識の内部枝が1本あるだけで、標識のある枝の支持値まで集計から落ちていた。無標識の枝だけを欠損として扱い、GeneRaxに対する厳密な検査を維持した。集計スクリプトの更新が既存結果の再利用判定に反映されるようにした。[集計](../../workflow/support/orthogroup_statistics.py) |
| CSUBSTの図と候補表 | OCNCoD図のヒストグラムに別の指標の閾値が描かれていた。散布図と同じ引数から描画し、描画時の表全体のコピーを削除した。群ごとの抽出が行番号をインデックスラベルと取り違える不具合、抽出数の説明、結果の再利用判定も修正した。[描画と選択](../../workflow/support/csubst_site_wrapper.py) |
| CSUBSTのアーカイブ | 結果ディレクトリのリンク先を解決してからリンクを検査していた。直接の子ディレクトリであることを確認してから書き込むようにした。形質名に角括弧が含まれても、別の形質の退避ZIPを削除しないようにした。[回帰テスト](../../workflow/tests/test_csubst_site_wrapper.py) |
| MUL-treeの入力名 | ファイル名に許容されるUnicode行区切りや垂直タブを別レコードと誤認していた。出力側が使う物理行の区切りで読むようにした。[リーダー](../../workflow/support/parse_grampa.py) |
| 分類情報のメモリ | 分類ランクと系統情報を解決する各オブジェクトが、処理終了後もグローバルキャッシュに保持されていた。キャッシュの寿命を各オブジェクトに合わせた。同じ入力・200個のオブジェクトで、GC後の残存数が200から0になり、出力のSHA-256と反復参照時の問い合わせ回数は一致した。[分類ランク](../../workflow/support/scaffold_taxonomy.py)・[系統情報](../../workflow/support/focus_hgt_context_annotations.py) |
| `dev` とコンテナ | `dev bump patch --dry-run` が実際にVERSIONを書き換え、通常更新でもファイル権限を変えていた。引数を転送し、更新時の権限を引き継ぐようにした。CIで明示的な `MODE=load` がレジストリへのpushに変わる分岐と、その回避用の環境変数を削除した。ReportLab 5.1.2とPillow 12.3.0の不整合を、DockerとApptainer共通の依存指定で修正した。[開発コマンド](../../dev)・[ビルド](../../container/buildx.sh)・[依存指定](../../container/pip-compatibility.requirements.txt) |
| 未使用コードと保守 | 呼び出しのない非公開関数5件、到達不能な `return` 2件、環境のインストール時に同じログを複製する処理を削除した。Ruffの対象に現役のベンチマーク2本を加え、過去レビュー2件のマシン固有のリンク36件を相対リンクとコミット固定リンクに直した。[開発手順](../development-and-tests.md) |
| テスト間の干渉 | 統計集計のテスト2ファイルが、後続のテストにも残る偽の `kftools` を設定していた。集計では必要な入力を処理するときに該当関数を読み込み、偽モジュールの登録と8か所の一時パッケージ作成を削除した。[対象テスト](../../workflow/tests/test_orthogroup_statistics_fimo.py) |
| Docker検証時の描画キャッシュ | ホストUIDでの実行時に `/.config/matplotlib` に書き込めず、描画プロセスが個別の一時キャッシュを作っていた。検証コンテナ内の `/tmp/matplotlib` を指定し、PDFとSVGの出力時に警告が消えることを確認した。[実行ラッパー](../../workflow/tests/run_in_runtime.sh) |
| 全fastレーンで検出した3件 | 図の凡例が仕様どおり `Gene family` になった後も、幅違いのテスト2件が旧名 `Ortholog` を探していた。凡例と回転ラベルの距離を検証する条件を維持し、表示名を更新した。残る1件では、空の出力先を初回作成に使えるか判定するコードを静的検査がキャッシュ再利用と誤認した。実際の再利用は `stage()` がレシートと全出力のハッシュで判定しており、リポジトリ所定の注記でその根拠を記録した。[凡例の仕様](../presence-absence.md)・[出力ガード](../../workflow/support/gene_model_transcriptome.py)・[再利用判定](../../workflow/support/rescue_gene_models.py) |

追跡対応で、CSUBSTの `--max_per_og` を正数にすると各群の `OCNany2spe` 上位を残す方式に変更した。既定の0は群内の件数を制限しない。[候補の選択順序](../configuration-and-common-parameters.md#candidate-limits-in-csubst-sites)

## 0.8.513の監査で挙がった確認事項

| 優先度 | 場所 | 確認事項 |
| --- | --- | --- |
| 中 | ARM64版GeneRaxの配布パッケージ | Dockerビルド中、Biocondaの `generax 2.1.3 h140611f_3` は付属のsmoke試験で終了コード134となった。既存のビルド処理で `h140611f_2` に切り替えると、同じ試験が通った。`_3` 以降への切り替えや回避処理の削除には、配布元ビルドでの再検証が必要。[既存の試験と切替条件](../../container/scripts/ensure_generax_stable.sh) |
| 中 | テストの `runtime` レーン | `python3 workflow/tests/run_checks.py runtime --list workflow/tests/test_iqtree_ml_outputs.py` を実行すると、同じ明示パスが主テストと追加テストの両方に出る。さらにHGT・ダウンロード・R試験も選ばれる。明示パスを指定したときも追加試験を必須とするかを決めたい。現状、単一ファイルだけの検証には `bash workflow/tests/run_in_runtime.sh python -m pytest -q FILE` が使える。[ランナー](../../workflow/tests/run_checks.py) |
| 中 | 外部から呼べる補助関数36件 | 現行ソースで名前による呼び出しを見つけられなかった。利用者のジョブスクリプトやノートブックからの利用を調べてから削除できる。候補名は下表。 |
| 中 | GO富化の既定方式 | `event` は対象群に出現したGOを使う既存方式。固定したGO集合で検定する `event_all_go` もある。既定を変えると過去結果との比較や補正後のP値に影響する。公開解析でどちらを標準とするかが判断点。[方式と出力](../go-enrichment.md) |
| 低 | 過去のベンチマーク記録 | `docs/benchmarks/` に追跡ファイル1,722件、展開時53.5 MiBがある。再現に使う入力、数値、検証ログを含む。履歴を別保管する場合は、残す比較と参照先を先に指定する必要がある。[収録資料](../benchmarks/) |
| 低 | 作業ツリーの `VERSION` のアクセス権 | 監査時は `0600` だった。更新時に権限が変わる不具合は修正したが、このファイルを他ユーザーにも読める状態にするかは共有運用次第。Gitは通常ファイルの所有者・グループの読み取り権を記録しない。[対象ファイル](../../VERSION) |

### 監査時に外部利用を調べた36件

`workflow/support/` 以下を対象に、Python、R、シェルの定義を抽出し、ソース・テスト・運用文書で名前の出現を照合した。名前を動的に組み立てる呼び出しや、別プロジェクトの利用はこの方法では判定できない。

| ファイル | 関数 |
| --- | --- |
| [score_hgt_candidates.py](../../workflow/support/score_hgt_candidates.py) | `resolve_taxonomy_rank_name`, `serialize_taxonomy_ranks` |
| [reconciliation_database.py](../../workflow/support/reconciliation_database.py) | `xml_species_map` |
| [gff2genestat.py](../../workflow/support/gff2genestat.py) | `add_gene_delim` |
| [annotate_stat_branch_query_markers.py](../../workflow/support/annotate_stat_branch_query_markers.py) | `node_matches_query` |
| [resolve_binary_trait_foregrounds.py](../../workflow/support/resolve_binary_trait_foregrounds.py) | `read_trait_table` |
| [generate_species_trait.py](../../workflow/support/generate_species_trait.py) | `parse_optional_float_option`, `split_csv_tokens` |
| [locking.py](../../workflow/support/format_species_download/locking.py) | `parse_content_range`, `parse_unsatisfied_content_range_total` |
| [grouping.py](../../workflow/support/format_species_annotation/grouping.py) | `gff_aliases_from_attributes` |
| [source_identity.py](../../workflow/support/format_species_annotation/source_identity.py) | `iter_source_gff_lines` |
| [reformat_uniprot_diamond.py](../../workflow/support/reformat_uniprot_diamond.py) | `init_output_frame` |
| [format_species_manifest.py](../../workflow/support/format_species_manifest.py) | `manifest_has_cds_source`, `manifest_has_annotation_source` |
| [iqtree2mapnh.py](../../workflow/support/iqtree2mapnh.py) | `normalize_nuc_counts` |
| [format_species_common.py](../../workflow/support/format_species_common.py) | `figshare_gff_candidate_sort_key` |
| [cafe_go_enrichment.r](../../workflow/support/cafe_go_enrichment.r) | `explode_rows_multi` |
| [gg_shared_lock.sh](../../workflow/support/gg_shared_lock.sh) | `gg_stat_mtime_epoch`, `gg_lock_pid_is_alive`, `gg_lock_hostname`, `gg_lock_boot_id` |
| [01_runtime_config.sh](../../workflow/support/gg_util/01_runtime_config.sh) | `gg_csv_append` |
| [02_container_scheduler.sh](../../workflow/support/gg_util/02_container_scheduler.sh) | `variable_SGEnizer` |
| [03_species_helpers.sh](../../workflow/support/gg_util/03_species_helpers.sh) | `gg_cdskit_localize_default_model` |
| [04_busco_runtime.sh](../../workflow/support/gg_util/04_busco_runtime.sh) | `gg_seqkit_grep_by_patterns_from_infile_list` |
| [06_workspace_validation.sh](../../workflow/support/gg_util/06_workspace_validation.sh) | `gg_artifact_audit`, `check_species_protein` |
| [07_execution_runtime.sh](../../workflow/support/gg_util/07_execution_runtime.sh) | `gg_test_shell_commands`, `gg_test_r_packages` |
| [08_execution_reporting.sh](../../workflow/support/gg_util/08_execution_reporting.sh) | `gg_is_sge_task_present_in_squeue`, `gg_is_sge_task_present_in_qstat`, `gg_get_slurm_array_master_job_id`, `ensure_scheduler_defaults` |
| [10_reference_databases.sh](../../workflow/support/gg_util/10_reference_databases.sh) | `ensure_silva_rrna_ref_db` |
| [11_fasta.sh](../../workflow/support/gg_util/11_fasta.sh) | `get_fasta_extensions_for_grep` |

## 監査の範囲

追跡確認では、手元の `origin/main` にIQ-TREEの支持値修正（`9f65ab14`）とMUL-treeのファイル名修正（`b5ebcc93`）があり、該当箇所を作業ツリーと照合できた。上表の36関数は、隣接する54チェックアウトのスクリプトとノートブックでも名前を検索した。別のGeneGalleon作業ツリーでは `gg_artifact_audit` をgene summaryが実際に呼んでいるため、この関数は削除対象から外す。残る35件についてHPC側のジョブや手元にないノートブックの利用は未確認。

開始時点の追跡対象は3,194ファイル。8本のエントリーポイントと10本のcoreの構成、コンテナのビルド・検証経路、テスト選択、文書の参照先を確認した。Python 927ファイルに対して構文木、重複定義、到達不能文を調べた。JSON 879件、YAML 8件、TOML 1件をパースし、研究入力内のgzip 15件を末尾まで読みCRCを検査した。Rのtreevisパッケージではエクスポート93件の定義を照合した。研究データの生物学的正しさや、全設定の組み合わせまで検証したものではない。

## 0.8.513作業ツリーでの検証記録

Dockerは `GG_TEST_RUNTIME=docker` とローカルタグ `local/genegalleon:audit-3bb41ea4-20261201` を使用した。初回に既存の開発イメージの鮮度不一致を検出したため、標準エントリーポイントで再ビルドした。Rレーン20コマンドは中間イメージ `2262c07aeb3d` で実行した。fast全件・静的レーン・smoke・対象333件・R全ファイルのパース・実際のPDF/SVG出力は最終イメージ `cf972a21f7c3` で確認した。いずれの実行でもラッパーの鮮度検査を通した。

| 環境 | コマンド・対象 | 結果 |
| --- | --- | --- |
| macOS arm64 | `bash ./dev lint`、`bash ./dev config-check`、`actionlint`、複合Actionsの検査、CIと同じShellCheck、`git diff --check` | 合格。lintにはBash 5を使用。エントリーポイント8本と共通パラメーター27件を照合。 |
| macOS arm64、Python 3.14 | `python workflow/tests/run_checks.py static -p no:cacheprovider`、`python -m pytest -q workflow/tests/test_validation_runner.py workflow/tests/test_development_tooling.py` | 静的テスト311件、開発ツール・検証ランナー71件が合格。CI設定・コンテナ方針に絞った再検証も85件合格。件数には重複がある。 |
| Linux arm64、Docker | `bash ./dev check smoke`、`bash ./dev check static`、`bash ./dev check fast workflow/tests/test_validation_runner.py workflow/tests/test_development_tooling.py -x` | 5件、311件、71件合格。smokeの66件はレーンの選択外。 |
| 同Docker | `bash ./dev check fast --workers 4 -ra --tb=short -p no:cacheprovider` | 3件の失敗を修正後、8,854件とサブテスト20件が合格。308.25秒。警告9件のうち8件はアーカイブキュー試験のスレッド使用中の `fork`、1件は23遺伝子が複数の図のブロックに含まれることを知らせる仕様上の警告。 |
| 同Docker | `bash ./dev check fast --workers 2 workflow/tests/test_gene_family_archive_queue.py -W error::DeprecationWarning -p no:cacheprovider` | 上の警告を受け、並行発行試験の8ワーカーを `spawn` で起動するよう変更。対象ファイル43件が警告なしで合格した。 |
| 同Docker | `bash workflow/tests/run_in_runtime.sh python -m pytest -q --gg-strict-runtime` で関係する13ファイルまたは個別ケースを指定 | 333件合格、スキップ0件。CSUBST、IQ-TREE、MUL-tree、分類照会、統計集計、成果物の復元・再利用、PGLSを含む。CSUBSTで実際にSVGと1ページのPDFを出力し、再読込と描画後のFigure登録数も確認。 |
| 同Docker | `bash ./dev check r`、`bash workflow/tests/run_in_runtime.sh Rscript workflow/tests/test_r_scripts_parse.R` | Rレーンの全20コマンドが合格。ワークフローのRスクリプト35件をパースし、treevisの `R CMD check` は `Status: OK`。さらに追跡対象と新規のRファイル67件をすべてパースした。 |

SIFの実行にはApptainerまたはSingularityが必要で、このmacOSホストにはどちらも存在しなかった。実データによる全段の再解析、GPUによるモデル適格性試験、Linux amd64の実行は今回の検証範囲外。
