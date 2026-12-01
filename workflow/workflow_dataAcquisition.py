import os
import subprocess
import logging
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd
from Bio.Align import PairwiseAligner
import hashlib
import gc
import time

from workflow.utils.taxonomy import audit_genbank, entrez_term
from workflow.utils.ncbi_accession import eh_refseq

class workflowAquisitionDatasetNCBI:
    def __init__(self, email, work_dir="workflow_dataAcquisition",
                 initial_min_length=700, refined_min_length=700,
                 utr5_end=None, utr3_start=None, similarity_threshold=0.99, retmax=1000,
                 taxon_filter=None, strict_taxonomy=False):
        """
        Inicializa os parâmetros do workflow.
        
        Parameters
        ----------

        email : str
            E-mail para consulta ao GenBank (obrigatório para Entrez).
        work_dir : str
            Diretório base para salvar os arquivos intermediários e finais.
        initial_min_length : int
            Comprimento mínimo (em pb) para filtrar sequências inicialmente.
        refined_min_length : int
            Comprimento mínimo para o dataset refinado.
        utr5_end : int or str
            Posição final do UTR 5' (se conhecido); se None, não será removido.
        utr3_start : int or str
            Posição inicial do UTR 3' (se conhecido); se None, não será removido.
        similarity_threshold: float
            Limite para considerar duas sequências como idênticas (para remoção de duplicatas/overrepresentation).
        retmax : int
            Limite de sequências que serão baixadas.
        """
        if initial_min_length and refined_min_length and initial_min_length > refined_min_length:
            raise ValueError("initial_min_length não pode ser maior que refined_min_length")
        
        Entrez.email = email
        self.work_dir = work_dir
        os.makedirs(self.work_dir, exist_ok=True)
        
        self.logger = logging.getLogger("ZikaWorkflow")
        self.logger.setLevel(logging.INFO)
        log_path = os.path.join(self.work_dir, "workflow.log")
        file_handler = logging.FileHandler(log_path)
        formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
        file_handler.setFormatter(formatter)
        if not self.logger.handlers:
            self.logger.addHandler(file_handler)
        
        self.logger.info("Workflow iniciado com os seguintes parâmetros:")
        self.logger.info(f"email: {email}")
        self.logger.info(f"work_dir: {work_dir}")
        self.logger.info(f"initial_min_length: {initial_min_length}")
        self.logger.info(f"refined_min_length: {refined_min_length}")
        self.logger.info(f"utr5_end: {utr5_end}")
        self.logger.info(f"utr3_start: {utr3_start}")
        self.logger.info(f"similarity_threshold: {similarity_threshold}")
        self.logger.info(f"retmax: {retmax}")

        self.initial_min_length = initial_min_length
        self.refined_min_length = refined_min_length
        self.utr5_end = utr5_end
        self.utr3_start = utr3_start
        self.similarity_threshold = similarity_threshold
        self.retmax = retmax

        # M2.2 / D6 — o clado é declarado pelo experimento, nunca presumido pelo
        # código. `None` significa "sem filtro", e isso vira um fato registrado,
        # não uma omissão. Ver workflow/utils/taxonomy.py.
        self.taxon_filter = taxon_filter
        self.strict_taxonomy = strict_taxonomy
        self.taxonomy_audit = None
        self.logger.info(
            f"filtro taxonômico: {taxon_filter.taxid + ' (' + taxon_filter.name + ')' if taxon_filter else 'NENHUM'}"
            f"{' — modo estrito' if strict_taxonomy else ''}")
        
        self.custom_filters = []

    def download_sequences(self, query, output_file, batch_size=5):
        """
        Baixa sequências do GenBank usando o Biopython com download em lotes.
        
        Parameters
        ----------
        query : str
            String de consulta para o GenBank.
        output_file : str
            Caminho para salvar as sequências baixadas.
        batch_size : int
            Número de sequências por lote (default: 5 para evitar timeout)
        """
        self.logger.info(f"Baixando sequências com query: {query}")
        print(f"\n📥 Baixando sequências...")
        
        Entrez.sleep_between_tries = 30
        Entrez.max_tries = 5
        Entrez.socket_timeout = 120
        
        try:
            if not query or query.strip() == "":
                self.logger.warning("Query vazia, criando arquivo vazio")
                with open(output_file, "w") as f:
                    f.write("")
                return
            
            self.logger.info("Buscando IDs no NCBI...")
            print("   Buscando IDs...")
            
            # Primeira defesa (M2.2): restringir a busca ao clado declarado.
            termo = entrez_term(query, self.taxon_filter)
            if termo != query:
                self.logger.info(f"Termo com filtro taxonômico: {termo}")
            handle = Entrez.esearch(db="nucleotide", term=termo, retmax=self.retmax)
            record = Entrez.read(handle)
            handle.close()
            
            if not record["IdList"]:
                self.logger.warning("Nenhum resultado encontrado para a query")
                with open(output_file, "w") as f:
                    f.write("")
                return
            
            id_list = record["IdList"]
            total_ids = len(id_list)
            self.logger.info(f"Número de IDs encontrados: {total_ids}")
            print(f"   Encontrados {total_ids} IDs")
            
            self.logger.info(f"Iniciando download em lotes de {batch_size} sequências...")
            print(f"   Baixando em lotes de {batch_size} sequências...")
            
            if os.path.exists(output_file):
                os.remove(output_file)
            
            sucessos = 0
            falhas = 0
            
            for i in range(0, total_ids, batch_size):
                batch_ids = id_list[i:i+batch_size]
                lote_num = i//batch_size + 1
                total_lotes = (total_ids - 1)//batch_size + 1
                
                self.logger.info(f"Baixando lote {lote_num}/{total_lotes} ({len(batch_ids)} sequências)")
                print(f"    Lote {lote_num}/{total_lotes}... ", end="", flush=True)
                
                for tentativa in range(3):  
                    try:
                        handle = Entrez.efetch(
                            db="nucleotide", 
                            id=batch_ids, 
                            rettype="gb", 
                            retmode="text"
                        )
                        
                        data = handle.read()
                        handle.close()
                        
                        if data:
                            with open(output_file, "a") as out_f:
                                out_f.write(data)
                            
                            tamanho_kb = len(data)/1024
                            self.logger.info(f"  Lote {lote_num} baixado ({tamanho_kb:.1f} KB)")
                            print(f" {len(batch_ids)} seqs ({tamanho_kb:.0f} KB)")
                            sucessos += len(batch_ids)
                            break  
                        else:
                            raise Exception("Dados vazios")
                            
                    except Exception as e:
                        self.logger.warning(f"Tentativa {tentativa+1}/3 falhou: {e}")
                        if tentativa < 2:  
                            import time
                            time.sleep(5 * (tentativa + 1))  
                        else:
                            self.logger.error(f"Falha definitiva no lote {lote_num}")
                            print(f" falha após 3 tentativas")
                            falhas += len(batch_ids)
                
                if lote_num < total_lotes:
                    import time
                    time.sleep(3)
            
            self.logger.info(f"Download concluído: {sucessos} sucessos, {falhas} falhas")
            print(f"\n   Resultado final: {sucessos} sequências baixadas, {falhas} falhas")
            
            if os.path.exists(output_file) and os.path.getsize(output_file) > 0:
                count = sum(1 for _ in SeqIO.parse(output_file, "genbank"))
                self.logger.info(f"Arquivo final contém {count} sequências")
                print(f"   Arquivo salvo com {count} sequências")
            else:
                self.logger.error("Arquivo de download está vazio!")
                print(f"   ERRO: Arquivo vazio!")
                
        except Exception as e:
            self.logger.error(f"Erro fatal no download: {e}")
            print(f"\n Erro fatal: {e}")
            with open(output_file, "w") as f:
                f.write("")

    
    def download_from_csv(self, csv_path, output_file):
        """
        Baixa sequências com base em accession numbers listados em um CSV.
        
        Parameters
        ----------
        csv_path : str
            Caminho para o arquivo CSV contendo coluna 'Accession'.
        output_file : str
            Caminho do arquivo de saída (formato GenBank).
        """
        self.logger.info(f"Lendo CSV: {csv_path}")
        try:
            df = pd.read_csv(csv_path)
            if 'Accession' not in df.columns:
                raise ValueError("O CSV precisa conter uma coluna 'Accession'")
            
            accession_list = df['Accession'].dropna().astype(str).tolist()
            self.logger.info(f"Total de accessions encontrados: {len(accession_list)}")

            handle = Entrez.efetch(db="nucleotide", id=accession_list, rettype="gb", retmode="text")
            with open(output_file, "w") as f:
                f.write(handle.read())
            handle.close()
            self.logger.info(f"Sequências baixadas e salvas em: {output_file}")
        except Exception as e:
            self.logger.error(f"Erro ao processar CSV: {e}")

            
    def filter_sequences(self, input_file, output_file):
        """
        Versão otimizada com processamento em lote e limpeza de memória.
        """
        print(f"Iniciando filtragem otimizada: {input_file}")
        self.logger.info(f"Iniciando filtragem otimizada: {input_file}")
        
        if not os.path.exists(input_file) or os.path.getsize(input_file) == 0:
            with open(output_file, "w") as f:
                f.write("")
            return []
        
        try:
            filtered = []
            # str(seq) maiúscula -> índice em `filtered`. Antes era um `set`
            # (só sabia dizer "já vi"); precisa ser dict para D23/DEC-082
            # poder relabelar a posição certa quando o duplicado é RefSeq.
            posicao_por_sequencia = {}
            batch_size = 5

            # Usar gerador, NÃO list()
            for i, rec in enumerate(SeqIO.parse(input_file, "genbank")):
                try:
                    if rec.seq is None or len(rec.seq) == 0:
                        continue

                    if self.initial_min_length is not None and len(rec.seq) < self.initial_min_length:
                        continue

                    seq_str = str(rec.seq).upper()
                    indice_existente = posicao_por_sequencia.get(seq_str)
                    if indice_existente is not None:
                        # D23/DEC-082: mesma sequência já vista. RefSeq
                        # prevalece sobre GenBank, relabelando NA POSIÇÃO em
                        # que o sobrevivente por ordem de chegada já está —
                        # o conjunto não é reordenado (opção (A) do DEC-082).
                        sobrevivente = filtered[indice_existente]
                        if eh_refseq(rec.id) and not eh_refseq(sobrevivente.id):
                            self.logger.info(
                                f"D23/DEC-082: {rec.id} (RefSeq) substitui "
                                f"{sobrevivente.id} (GenBank) na posição "
                                f"{indice_existente} — mesma sequência, RefSeq preferido."
                            )
                            filtered[indice_existente] = rec
                        continue

                    posicao_por_sequencia[seq_str] = len(filtered)
                    filtered.append(rec)

                    if len(filtered) % batch_size == 0:
                        gc.collect()

                except Exception as e:
                    self.logger.warning(f"Erro ao processar sequência {rec.id}: {e}")
                    continue

            SeqIO.write(filtered, output_file, "genbank")
            self.logger.info(f"Total de sequências filtradas: {len(filtered)}")

            # Limpar referência grande — NUNCA a que é devolvida (achado
            # incidental: o código anterior fazia `del filtered` e em seguida
            # `return filtered`, o que sempre lançava `UnboundLocalError`,
            # sempre caía no `except` mais abaixo, e sempre reescrevia
            # `output_file` como vazio — nenhuma filtragem por
            # `initial_min_length` jamais sobreviveu além deste ponto).
            del posicao_por_sequencia
            gc.collect()

            return filtered
            
        except Exception as e:
            self.logger.error(f"Erro na filtragem: {e}")
            with open(output_file, "w") as f:
                f.write("")
            return []

    def remove_utrs(self, input_file, output_file):
        """
        Passo 3: Remove regiões UTR se as posições forem fornecidas.
        Caso contrário, apenas copia o arquivo de entrada.
        Parameters
        ----------

        input_file: str
            Arquivo de entrada com as sequências (formato GenBank).
        output_file: str
            Arquivo de saída com as sequências sem UTRs.
        """
        print("Removendo UTRs (se as posições estiverem definidas)...")
        self.logger.info("Removendo UTRs (se as posições estiverem definidas)...")
        try:
            records = []
            for rec in SeqIO.parse(input_file, "genbank"):
                if self.utr5_end is not None and self.utr3_start is not None:
                    cds_features = [feat for feat in rec.features if feat.type == "CDS"]
                    if cds_features:
                        cds = cds_features[0]
                        cds_seq = cds.extract(rec.seq)
                        new_rec = SeqRecord(cds_seq, id=rec.id, name=rec.name,
                                        description=rec.description + " | CDS only", 
                                        annotations=rec.annotations)
                        records.append(new_rec)
                    else:
                        self.logger.warning(f"Sequência {rec.id} não tem feature CDS, mantendo original")
                        records.append(rec)
                else:
                    records.append(rec)
            SeqIO.write(records, output_file, "genbank")
        except Exception as e:
            self.logger.error(f"Erro ao remover UTRs: {e}")

    
    def trim_poxvirus_terminals(self, input_file, output_file, trim_5prime_bp=13000, trim_3prime_bp=13000):
        """
        Remove as Inverted Terminal Repeats (ITRs) das extremidades.
        Baseado em Li et al. (2007), que utilizou um core conservado de ~160kb.
        """
        trimmed_records = []
        records = list(SeqIO.parse(input_file, "genbank"))
        
        for record in records:
            seq_length = len(record.seq)
            
            # Validação de segurança: só corta se o genoma for realmente completo
            # (Garante que sobrará um core viável de pelo menos 100kb)
            if seq_length > (trim_5prime_bp + trim_3prime_bp + 100000):
                start_idx = trim_5prime_bp
                end_idx = seq_length - trim_3prime_bp
                
                core_record = record[start_idx:end_idx]
                
                # Atualiza os metadados para não haver confusão na árvore filogenética
                core_record.id = f"{record.id}_core"
                core_record.description = f"{record.description} | Trimmed: {trim_5prime_bp}bp (5') and {trim_3prime_bp}bp (3')"
                
                trimmed_records.append(core_record)
                logging.info(f"Trimmed {record.id}: Original {seq_length}bp -> Core {len(core_record.seq)}bp")
            else:
                logging.warning(f"Atenção: Sequência {record.id} muito curta ({seq_length}bp) para trimming. Mantida original.")
                trimmed_records.append(record)
        SeqIO.write(records, output_file, "genbank")
        return trimmed_records
    
    def refine_dataset(self, input_file, output_file):
        """
        Passo 4: Refina o conjunto de dados:
          - Filtra por um comprimento mínimo mais alto (ex.: 9000 nt).
          - (Opcional) Remove sequências muito similares para reduzir super-representação.
        
        Parameters
        ----------

        input_file: str
            Arquivo de entrada com as sequências (após remoção de UTRs).
        output_file: str
            Arquivo de saída com o dataset refinado.
        """
        print("Refinando o dataset...")
        self.logger.info("Refinando o dataset...")
        try:
            records = list(SeqIO.parse(input_file, "genbank"))
            refined = []
            # hash -> índice em `refined` (era um `set`; precisa ser dict
            # para D23/DEC-082 poder relabelar a posição certa).
            posicao_por_hash = {}

            for rec in records:
                if self.refined_min_length is not None and len(rec.seq) < self.refined_min_length:
                    continue

                seq_hash = hashlib.md5(str(rec.seq).encode()).hexdigest()
                indice_existente = posicao_por_hash.get(seq_hash)
                if indice_existente is not None:
                    # D23/DEC-082: mesma sequência já vista (por hash). RefSeq
                    # prevalece sobre GenBank, relabelando NA POSIÇÃO em que o
                    # sobrevivente por ordem de chegada já está.
                    sobrevivente = refined[indice_existente]
                    if eh_refseq(rec.id) and not eh_refseq(sobrevivente.id):
                        self.logger.info(
                            f"D23/DEC-082: {rec.id} (RefSeq) substitui "
                            f"{sobrevivente.id} (GenBank) na posição "
                            f"{indice_existente} — mesma sequência, RefSeq preferido."
                        )
                        refined[indice_existente] = rec
                    continue

                posicao_por_hash[seq_hash] = len(refined)
                refined.append(rec)

            SeqIO.write(refined, output_file, "genbank")
            self.logger.info(f"Dataset refinado com {len(refined)} sequências")
        except Exception as e:
            self.logger.error(f"Erro ao Refinar dataset: {e}")


    def is_similar_to_existing(self, record, existing_records, sample_size=5):
        """
        Verifica se uma sequência é similar às sequências existentes.
        Usa amostragem para melhor performance com grandes datasets.
        
        Parameters
        ----------
        record : SeqRecord
            Sequência a ser verificada.
        existing_records : list
            Lista de SeqRecords já incluídos.
        sample_size : int
            Número máximo de sequências para comparar (amostragem).
            
        Returns
        -------
        bool
            True se similar acima do threshold, False caso contrário.
        """
        if not existing_records:
            return False
            
        aligner = PairwiseAligner()
        aligner.mode = 'global'
        
        import random
        sample_records = random.sample(existing_records, min(sample_size, len(existing_records)))
        
        for existing_rec in sample_records:
            try:
                alignment = aligner.align(record.seq, existing_rec.seq)
                best_score = alignment[0].score
                max_possible = max(len(record.seq), len(existing_rec.seq))
                similarity = best_score / max_possible
                
                if similarity >= self.similarity_threshold:
                    return True
            except Exception as e:
                self.logger.warning(f"Erro no alinhamento entre {record.id} e {existing_rec.id}: {e}")
                continue
                
        return False

    def add_outgroup(self, input_file, outgroup_file, output_file):
        """
        Passo 5: Adiciona a(s) sequência(s) de outgroup ao dataset refinado.
        
        Parameters
        ----------

        input_file: str
            Arquivo do dataset refinado (formato GenBank).
        outgroup_file: str
            Arquivo com a(s) sequência(s) do outgroup (formato GenBank).
        output_file: str
            Arquivo final combinando dataset e outgroup.
        """
        print("Adicionando outgroup...")
        self.logger.info("Adicionando outgroup...")
        try:
            records_dataset = list(SeqIO.parse(input_file, "genbank"))
            records_outgroup = list(SeqIO.parse(outgroup_file, "genbank"))
            combined = records_dataset + records_outgroup
            SeqIO.write(combined, output_file, "genbank")
            self.logger.info(f"Dataset com outgroup salvo em: {output_file}")
        except Exception as e:
            self.logger.error(f"Erro ao adicionar outgroup: {e}")

    def align_sequences(self, input_file, output_file, mafft_path="mafft"):
        """
        Passo 6: Alinha as sequências utilizando MAFFT.
        
        Parameters
        ----------

        input_file: str
            Arquivo de entrada (formato Genbank ou FASTA).
        output_file: str
            Arquivo de saída com o alinhamento (formato FASTA).
        mafft_path: str
            Caminho para o executável do MAFFT (assumindo que esteja no PATH, por padrão "mafft").
        """
        print("Alinhando sequências com MAFFT...")
        self.logger.info("Alinhando sequências com MAFFT...")
        try:
            fasta_temp = os.path.join(self.work_dir, "temp_sequences.fasta")
            records = list(SeqIO.parse(input_file, "genbank"))
            SeqIO.write(records, fasta_temp, "fasta")
            
            cmd = [mafft_path, "--auto", fasta_temp]
            with open(output_file, "w") as outf:
                subprocess.run(cmd, stdout=outf, check=True)
            self.logger.info(f"Alinhamento salvo em: {output_file}")
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Erro ao executar MAFFT: {e}")
        except Exception as e:
            self.logger.error(f"Erro inesperado no alinhamento: {e}")

    def verify_taxonomy(self, gb_file):
        """
        Confere a linhagem dos registros baixados contra o clado declarado.

        Roda **depois** do download, e é offline: a linhagem vem de
        `annotations['taxonomy']`, que o próprio registro carrega.

        Sem `taxon_filter` declarado, não confere nada — e diz isso no log, para
        que a ausência de filtro seja uma decisão visível e não um esquecimento.

        Parameters
        ----------
        gb_file : str
            Arquivo GenBank recém-baixado.

        Return
        ------
        TaxonomyAudit or None
            `None` quando não há filtro declarado.

        Raises
        ------
        ValueError
            Em `strict_taxonomy`, se algum registro estiver fora do clado.
        """
        if self.taxon_filter is None:
            self.logger.warning(
                "Sem filtro taxonômico declarado: nenhuma verificação de clado foi feita. "
                "Foi assim que crocodilepox entrou nos conjuntos de Variola (D6).")
            return None

        if not os.path.exists(gb_file):
            self.logger.warning(f"{gb_file} não existe; verificação taxonômica pulada.")
            return None

        auditoria = audit_genbank(gb_file, self.taxon_filter)
        alvo = self.taxon_filter.name

        self.logger.info(
            f"Verificação taxonômica ({alvo}): {len(auditoria.within)} dentro, "
            f"{len(auditoria.outside)} fora, {len(auditoria.unknown)} sem linhagem.")

        for acesso, info in sorted(auditoria.outside.items()):
            self.logger.error(f"  FORA de {alvo}: {acesso} — {info['organism']}")
        for acesso in auditoria.unknown:
            self.logger.warning(f"  sem anotação de taxonomia: {acesso}")

        if self.strict_taxonomy:
            auditoria.raise_if_contaminated()

        return auditoria

    def run_workflow(self, outgroup_query_or_file="", query=None ,csv_path = None, 
                     download_method = "query", expected_accessions_file=None):
        """
        Executa o workflow completo:
          1. Baixar sequências.
          2. Filtrar sequências.
          3. Remover UTRs.
          4. Refinar o dataset.
          5. Adicionar outgroup.
          6. Alinhar sequências.
        
        Parameters
        ----------

        query: str
            Query para baixar as sequências do GenBank.
        outgroup_query_or_file: str
            Pode ser uma query para o outgroup ou um arquivo já existente.
        expected_accessions_file : str, optional
            Arquivo com lista de accession numbers esperados do estudo original
        """
        self.logger.info("Iniciando o workflow completo...")
        raw_file = os.path.join(self.work_dir, "raw_sequences.gb")
        filtered_file = os.path.join(self.work_dir, "filtered_sequences.gb")
        no_utrs_file = os.path.join(self.work_dir, "no_utrs_sequences.gb")
        trim_itr_file = os.path.join(self.work_dir, "no_itrs_sequences.gb")
        refined_file = os.path.join(self.work_dir, "refined_dataset.gb")
        dataset_outgroup_file = os.path.join(self.work_dir, "dataset_with_outgroup.gb")
        alignment_file = os.path.join(self.work_dir, "final_alignment.fasta")
        
        if download_method == "query":
            self.download_sequences(query, raw_file, batch_size=5)
        elif download_method == "csv":
            self.download_from_csv(csv_path, raw_file)
        
        # Segunda defesa (M2.2 / D6): conferir a linhagem do que foi BAIXADO.
        # O filtro da consulta não cobre `download_method="csv"` nem um arquivo
        # fornecido à mão — uma verificação que só olha a consulta confia no que
        # deveria conferir.
        self.taxonomy_audit = self.verify_taxonomy(raw_file)

        raw_stats = self.verify_downloaded_accessions(
            raw_file, 
            expected_file=expected_accessions_file,
            stage="raw"
        )
        
        if len(raw_stats['missing']) > 0:
            missing_pct = (len(raw_stats['missing']) / 
                        (len(raw_stats['missing']) + len(raw_stats['accessions']))) * 100
            self.logger.warning(f"Dataset incompleto: {missing_pct:.1f}% dos accessions esperados faltando")
        
        filtered = self.filter_sequences(raw_file, filtered_file)
        if len(filtered) == 0:
            filtered_file = raw_file
            
        
        logging.info("Iniciando remoção das ITRs (13kb de cada extremidade)...")
        self.trim_poxvirus_terminals(filtered_file, trim_itr_file, trim_5prime_bp=13000, trim_3prime_bp=13000)

        self.verify_downloaded_accessions(
            trim_itr_file, 
            expected_file=expected_accessions_file,
            stage="Trim"
        )
        
        if self.utr5_end is not None and self.utr3_start is not None:
            self.remove_utrs(trim_itr_file, no_utrs_file)
        else:
            self.logger.info("Parâmetros UTR não definidos, pulando remoção")
            no_utrs_file = trim_itr_file
        
        self.refine_dataset(no_utrs_file, refined_file)
        
        if os.path.isfile(outgroup_query_or_file):
            outgroup_file = outgroup_query_or_file
            self.logger.info("Outgroup informado por arquivo.")
        else:
            outgroup_file = os.path.join(self.work_dir, "outgroup.gb")
            self.logger.info(f"Baixando outgroup com query: {outgroup_query_or_file}")
            self.download_sequences(outgroup_query_or_file, outgroup_file)
        
        self.add_outgroup(refined_file, outgroup_file, dataset_outgroup_file)
        
        self.logger.info("Workflow concluído com sucesso.")

    def generate_fasta(self, input_file, output_file):
        """
        Converte um arquivo de sequências (ex.: GenBank) em um arquivo FASTA.
        
        input_file: str
            Caminho do arquivo de entrada (formato GenBank).
        output_file: str
            Caminho do arquivo de saída (formato FASTA) que conterá todas as sequências.
        """
        self.logger.info(f"Gerando arquivo FASTA a partir de: {input_file}")
        try:
            records = list(SeqIO.parse(input_file, "genbank"))
            SeqIO.write(records, output_file, "fasta")
            self.logger.info(f"Arquivo FASTA gerado em: {output_file}")
            
        except Exception as e:
            self.logger.error(f"Erro ao gerar FASTA: {e}")

    def slice_file(self, input_file, output_prefix, slice_size=50):
        """
        Divide um arquivo de sequências (FASTA) em múltiplos arquivos, cada um contendo 
        no máximo 'slice_size' sequências.
        
        input_file: str
            Caminho para o arquivo FASTA de entrada.
        output_prefix: str
            Prefixo para os arquivos de saída; serão gerados arquivos com nome
                              <output_prefix>_1.fasta, <output_prefix>_2.fasta, etc.
        slice_size: str
            Número máximo de sequências por arquivo (default: 50).
        """
        self.logger.info(f"Iniciando a divisão do arquivo: {input_file}")
        try:
            records = list(SeqIO.parse(input_file, "fasta"))
            total_records = len(records)
            self.logger.info(f"Número total de sequências encontradas: {total_records}")
            
            output_dir = os.path.join(os.path.dirname(input_file), "slices")
            os.makedirs(output_dir, exist_ok=True)
            
            slice_number = 1
            for i in range(0, total_records, slice_size):
                slice_records = records[i:i+slice_size]
                output_file = os.path.join(output_dir, f"{output_prefix}_{slice_number}.fasta")
                SeqIO.write(slice_records, output_file, "fasta")
                self.logger.info(f"Arquivo gerado: {output_file} (Sequências: {len(slice_records)})")
                slice_number += 1
        except Exception as e:
            self.logger.error(f"Erro ao dividir o arquivo: {e}")
            
    def verify_downloaded_accessions(self, genbank_file, expected_file=None, stage="raw"):
        """
        Verifica os accession numbers baixados e gera relatório.
        
        Parameters
        ----------
        genbank_file : str
            Arquivo GenBank baixado
        expected_file : str, optional
            Arquivo com lista de accessions esperados (um por linha)
        stage : str
            Estágio do workflow (raw, filtered, refined)
        
        Returns
        -------
        dict
            Dicionário com estatísticas da verificação
        """
        self.logger.info(f"Verificando accessions em: {genbank_file} (estágio: {stage})")
        
        stats = {
            'total': 0,
            'accessions': [],
            'missing': [],
            'unexpected': [],
            'file_exists': os.path.exists(genbank_file),
            'file_size': os.path.getsize(genbank_file) if os.path.exists(genbank_file) else 0
        }
        
        try:
            if not stats['file_exists'] or stats['file_size'] == 0:
                self.logger.warning(f"Arquivo vazio ou não existe: {genbank_file}")
                return stats
            
            records = list(SeqIO.parse(genbank_file, "genbank"))
            stats['total'] = len(records)
            stats['accessions'] = [rec.id for rec in records]
            
            self.logger.info(f"Accessions encontrados: {stats['total']}")
            
            if expected_file and os.path.exists(expected_file):
                with open(expected_file, 'r') as f:
                    expected = [line.strip() for line in f if line.strip() and not line.startswith('#')]
                
                stats['missing'] = sorted(set(expected) - set(stats['accessions']))
                stats['unexpected'] = sorted(set(stats['accessions']) - set(expected))
                
                if stats['missing']:
                    self.logger.warning(f"Accessions esperados NÃO encontrados ({len(stats['missing'])}):")
                    for acc in stats['missing'][:10]:
                        self.logger.warning(f"  - {acc}")
                    if len(stats['missing']) > 10:
                        self.logger.warning(f"  ... e mais {len(stats['missing'])-10}")
                
                if stats['unexpected']:
                    self.logger.info(f"Accessions adicionais encontrados ({len(stats['unexpected'])}):")
                    for acc in stats['unexpected'][:10]:
                        self.logger.info(f"  + {acc}")
            
            report_file = os.path.join(self.work_dir, f"accession_report_{stage}.txt")
            with open(report_file, 'w') as f:
                f.write(f"=== Relatório de Accessions - Estágio: {stage} ===\n")
                f.write(f"Arquivo: {genbank_file}\n")
                f.write(f"Total de sequências: {stats['total']}\n")
                f.write(f"Data da verificação: {pd.Timestamp.now()}\n\n")
                
                f.write("=== Accessions Encontrados ===\n")
                for acc in sorted(stats['accessions']):
                    f.write(f"{acc}\n")
                
                if stats['missing']:
                    f.write("\n=== Accessions Esperados NÃO Encontrados ===\n")
                    for acc in stats['missing']:
                        f.write(f"{acc}\n")
                
                if stats['unexpected']:
                    f.write("\n=== Accessions Adicionais Encontrados ===\n")
                    for acc in stats['unexpected']:
                        f.write(f"{acc}\n")
            
            self.logger.info(f"Relatório salvo em: {report_file}")
            return stats
            
        except Exception as e:
            self.logger.error(f"Erro na verificação: {e}")
            return stats
    
if __name__ == "__main__":
    
    path = "workflow_dataAcquisition_coronavirus"
    covid_workflow = workflowAquisitionDatasetNCBI(
        email="email@dominio.com",
        work_dir=path,
        initial_min_length=29000,
        refined_min_length=29500,
        utr5_end=None,
        utr3_start=None,
        similarity_threshold=0.999,
        retmax=400
    )
    
    covid_workflow.run_workflow(
        query='("Severe acute respiratory syndrome coronavirus 2"[Organism] AND complete genome)',
        outgroup_query_or_file='"SARS coronavirus"[Organism]',
        download_method="query"
    )
    
    input_genbank = f"{path}/dataset_with_outgroup.gb"
    output_fasta = f"{path}/dataset_final.fasta"
    covid_workflow.generate_fasta(input_genbank, output_fasta)
    
