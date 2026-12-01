from workflow.utils import run_logging
from Bio import Phylo
from typing import Set
import os, sys, logging, datetime

current_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(current_dir, '../..'))

from workflow.utils.messages import Messages
from workflow.utils.treeUtils import (tree_to_dict, 
                                      calculate_tree_hash,
                                      encode_bipartition_to_int,
                                      encode_clade_to_int,
                                      encode_list_to_int, 
                                      download_sequences)
from workflow.stability.clade_identity import strip_accession_version

class SubtreeBuilder:
    """
    Classe responsável pela construção e manipulação de subárvores filogenéticas.

    Esta classe fornece métodos para a construção de subárvores a partir de uma árvore filogenética,
    cálculo e manipulação de hashes de subárvores, e exportação dessas subárvores para arquivos.

    Attributes
    ----------
    count_subtrees : int
        Contador para acompanhar o número de subárvores construídas.
    """
    
    def __init__(self, downloaded_sequences_cache: Set = set(),**kwargs):
        """
        Inicializa a instância da classe SubtreeBuilder.
        ----------
        Esta função atribui os valores dos argumentos fornecidos via kwargs como atributos
        da instância. Também inicializa uma instância de Messages e o contador de subárvores.

        Parameters
        ----------
        **kwargs : dict
            Dicionário contendo pares chave-valor que serão configurados como atributos da instância.

        Return
        ------
        None
        """
        for key, value in kwargs.items():
            setattr(self, key, value)
            
        # D22 — o log é aberto uma vez por execução, com o `run_id` no nome.
        # `garantir` não troca o que o workflow já configurou.
        run_logging.garantir(os.path.join(self.output_path, 'outputs'))
            
        self.messagesManager = Messages(logPath=self.output_path)
        self.downloaded_sequences_cache = downloaded_sequences_cache
        self.count_subtrees = 0
        
    def _add_internal_labels(self, tree):
        """
        Adiciona labels 'inner_X' aos nós internos que não possuem nome.
        """
        inner_count = 1
        for clade in tree.find_clades(order='postorder'):
            if not clade.is_terminal():  
                if not clade.name or clade.name.strip() == '' or clade.name == 'None':
                    clade.name = f'Inner{inner_count}'
                    inner_count += 1

    def subtree_constructor(self, path: str , name: str ) -> dict:
        """
        Constrói subárvores a partir de uma árvore filogenética e exporta os resultados.

        A função percorre a árvore principal e, para cada clado, constrói subárvores.
        Cada subárvore com mais de um terminal é exportada em um arquivo no formato especificado.
        Informações adicionais sobre as subárvores e seus hashes são impressas se resume_infos for True.

        Parameters
        ----------
        path : str
            Caminho para o arquivo contendo a árvore filogenética.
        name : str
            Nome do arquivo de saída para as subárvores.

        Return
        ------
        dict
            Um dicionário contendo informações sobre todas as subárvores geradas, incluindo seus terminais e metadados.
        """
        tree = Phylo.read(path, self.input_format)
        
        self._add_internal_labels(tree)
        
        name_tree = str(name.rsplit(".", 1)[0])
        tree_hash = calculate_tree_hash(tree)['terminal_hash']
        
        raw_data_sequences = os.path.join(self.output_path, 'outputs', 'raw_data_sequences.gb')
        
        tree_seqs = tree.get_terminals()
        # D29 — o item é a bipartição canônica, que precisa do conjunto inteiro de táxons.
        todos_os_terminais = [strip_accession_version(t.name) for t in tree_seqs]
        # D13 — o cache é por acesso sem versão: rótulo truncado não dispara novo download.
        new_seqs = [s for s in tree_seqs
                    if strip_accession_version(s.name) not in self.downloaded_sequences_cache]
        
        if new_seqs:
            logging.info(f"  Baixando {len(new_seqs)} novas sequências para {name_tree}...")
            download_sequences(tree, new_seqs, raw_data_sequences,log=logging)
            for s in new_seqs:
                self.downloaded_sequences_cache.add(strip_accession_version(s.name))
        else:
            logging.info(f"  Todas as sequências de {name_tree} já foram baixadas previamente.")

        if self.resume_infos:
            print('======================================================')        
            self.messagesManager.print_tree_info(name=name_tree, hash_value=tree_hash)

        tree_leaves_id = encode_clade_to_int(todos_os_terminais)

        dict_tree_terminals_hash = dict()
        dict_aux = dict()
        result_dict = dict()

        for clade in tree.find_clades():
            hash_list = list()
            subtree_list_termials = list()

            subtree = Phylo.BaseTree.Tree(clade)
            name_subtree = f'{name_tree}_{clade.name}'
            logging.info(f"Processando subárvore {name_subtree}")

            if clade.is_terminal():
                if not clade.name or clade.name == 'None':
                    continue 
                clade_hash = calculate_tree_hash(clade.name)['terminal_hash']
                dict_tree_terminals_hash[clade.name] = clade_hash
            
            if subtree.count_terminals() > 1:
                self.count_subtrees += 1 
                if self.resume_infos:
                    self.messagesManager.print_subtree_info(subtree=subtree, name=name_subtree)

                filepath_out = os.path.join(self.output_path, 'Subtrees', f'{name_tree}_{clade.name}.{self.output_format}')
                if os.path.exists(filepath_out):
                    logging.info(f"Subárvore {name_subtree} já existe. Pulando escrita, mas coletando dados...")
                else:
                    logging.info(f"Gerando nova subárvore: {name_subtree}")
                    Phylo.write(subtree, filepath_out, self.output_format)
                    self.count_subtrees += 1
                            
                subtree_terminal_names = list()

                for subtree_clade in subtree.find_clades():
                    name_terminal = subtree_clade.name
                    if subtree_clade.is_terminal():
                        logging.info(f"         Processando: {name_terminal}")
                        hash_result = calculate_tree_hash(name_terminal, subtree_clade.is_terminal(), gbk_file=raw_data_sequences)
                        hash_list.append(hash_result)
                        subtree_list_termials.append(hash_result['terminal_hash'])
                        subtree_terminal_names.append(hash_result['newick'])

                # D5 — a identidade do clado sai dos NOMES dos terminais, não da
                # lista de hashes na ordem de travessia. `..._legacy` fica só para
                # auditar artefatos antigos e nunca é usada como item de mineração.
                # D29 — o item é a bipartição canônica (`None` para o clado-raiz e
                # o de n-1 táxons); o clado como escrito fica em `..._rooted`.
                clade_id = encode_bipartition_to_int(subtree_terminal_names, todos_os_terminais)

                dict_aux[name_subtree] = {
                    'Terminals': subtree_list_termials,
                    'List_terminals_hash': clade_id,
                    'List_terminals_hash_rooted': encode_clade_to_int(subtree_terminal_names),
                    'Tree_terminals_hash': tree_leaves_id,
                    'List_terminals_hash_legacy': encode_list_to_int(subtree_list_termials),
                    'data_terminals': hash_list,
                    'metadata': tree_to_dict(clade)
                }

                if self.resume_infos:
                    self.messagesManager.print_list_clade(list_clades=subtree_list_termials, hash_value=clade_id)

        result_dict[name_tree] = dict_aux 

        if self.resume_infos:
            self.messagesManager.print_tree_clade_info(name=name_tree, dict_terminals=dict_tree_terminals_hash)
        logging.info(f"     Processamento de {name_tree} concluído.")
        return result_dict





