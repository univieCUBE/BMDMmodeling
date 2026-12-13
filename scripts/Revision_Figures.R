library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(stringr)
library(readr)

ko_col <- '#FC4E2A'; wt_col <- '#E69F00'; clamp_col <- '#2C7FB8'

# Figure 1A: final plotted cytosolic pathway differences.
f1 <- read_csv('Figure1A_Final_Plot_Values.csv',show_col_types=FALSE) %>%
  mutate(Process=factor(Process,levels=c('NADPH consumption','NADPH production')),
         Higher=if_else(Delta_KO_minus_WT>=0,'Cyp27a1 KO','WT'),
         Pathway=paste(Process,Subsystem,sep='___'),
         Pathway=factor(Pathway,levels=unique(Pathway)))
p1a <- ggplot(f1,aes(Pathway,Delta_KO_minus_WT,fill=Higher))+
  geom_hline(yintercept=0,colour='grey40',linewidth=.4)+
  geom_col(width=.75)+
  geom_text(aes(label=sprintf('%+.2f',Delta_KO_minus_WT),
                vjust=if_else(Delta_KO_minus_WT>=0,-.55,1.5)),
            fontface='bold',size=3.5)+
  facet_wrap(~Process,nrow=1,scales='free_x')+
  scale_x_discrete(labels=function(x) str_wrap(sub('^.*___','',x),width=14))+
  scale_fill_manual(values=c('Cyp27a1 KO'=ko_col,'WT'=wt_col))+
  scale_y_continuous(expand=expansion(mult=c(.15,.16)))+
  labs(title='Changes in cytosolic NADPH flux',x=NULL,
       y='Change in mean NADPH flux (KO - WT)',fill='Higher flux in')+
  theme_classic(base_size=13)+
  theme(strip.background=element_rect(fill='white',colour='black'),
        strip.text=element_text(face='bold'),
        axis.text.x=element_text(angle=35,hjust=1),legend.position='bottom')
ggsave('1_fig_cytosolic_NADPH.pdf',p1a,width=12,height=7)

# Figure 1B: percent changes from the original ACHR six-reaction summary.
f1b <- read_csv('Task2_Processed_ACHR_Six_Reactions.csv',show_col_types=FALSE) %>%
  mutate(Process=case_when(
    Label=='TRTR'~'NADPH consumption',Label=='GND'~'NADPH production',
    TRUE~'Nucleotide metabolism'),
    Process=factor(Process,levels=c('NADPH consumption','NADPH production','Nucleotide metabolism')),
    Label=factor(Label,levels=rev(c('TRTR','GND','IMP dehydrogenase',
                                  'Adenylate kinase','GMP synthetase','OMP decarboxylase'))))
p1b <- ggplot(f1b,aes(PercentChange_if_positive_WT_and_KO,Label))+
  geom_col(fill=ko_col,width=.65)+
  geom_text(aes(label=sprintf('%+.1f%%',PercentChange_if_positive_WT_and_KO)),
            hjust=-.12,size=3.6,fontface='bold')+
  facet_grid(Process~.,scales='free_y',space='free_y',switch='y')+
  scale_x_continuous(expand=expansion(mult=c(0,.23)))+
  labs(title='NADPH and nucleotide-associated flux changes',
       x='Change in mean sampled flux (KO relative to WT, %)',y=NULL)+
  theme_classic(base_size=13)+
  theme(strip.background=element_blank(),strip.text.y.left=element_text(angle=0,face='bold'),
        strip.placement='outside')
ggsave('1_fig_nucleotide_associated_flux.pdf',p1b,width=11,height=6)

# Figure 2: network-wide Cliff's delta ranking, six highlighted reactions.
ranked <- read_csv('Task2_Processed_ACHR_Overlap_5416_Ranking.csv',show_col_types=FALSE)
labels <- tibble(ReactionID=c('MAR04474','MAR03931','MAR04002','MAR04040','MAR04046','MAR04036'),
                 Short=c('GND','TRTR','ADK','IMPDH','GMPS','OMPDC'))
highlight <- inner_join(ranked,labels,by='ReactionID')
set.seed(123)
background <- ranked %>% filter(!ReactionID %in% labels$ReactionID)
display <- bind_rows(
  background %>% filter(AbsCliffsDelta<.999999),
  background %>% filter(AbsCliffsDelta>=.999999) %>% slice_sample(prop=.10))
p2 <- ggplot() +
  geom_hline(yintercept=0,colour='grey55',linewidth=.35)+
  geom_point(data=display,aes(Rank,CliffsDelta_WT_vs_KO),
             colour='grey70',alpha=.4,size=.8)+
  geom_point(data=highlight,aes(Rank,CliffsDelta_WT_vs_KO),
             colour=ko_col,size=3)+
  geom_label_repel(data=highlight,aes(Rank,CliffsDelta_WT_vs_KO,label=Short),
                   min.segment.length=0,size=3.3,max.overlaps=Inf)+
  coord_cartesian(ylim=c(-1.25,1.1))+
  labs(title='NADPH and nucleotide metabolism flux changes',
       x='Reaction rank',y="Cliff's delta (WT vs KO)")+
  theme_classic(base_size=13)
ggsave('2_fig_cliff_delta.pdf',p2,width=10,height=7)

# Figures 3A/3B: final GND intervention panel values.
f3 <- read_csv('Figure3_Final_Plot_Values.csv',show_col_types=FALSE)
long3 <- f3 %>%
  pivot_longer(cols=c(MeanWT,MeanKO,MeanClampedKO),
               names_to='Condition',values_to='Flux') %>%
  mutate(Condition=factor(Condition,levels=c('MeanWT','MeanKO','MeanClampedKO'),
                          labels=c('WT','Cyp27a1 KO','GND-constrained KO')),
         Reaction=factor(Reaction,levels=c('GND','Adenylate kinase',
           'IMP dehydrogenase','OMP decarboxylase','GMP synthetase')))
p3a <- ggplot(long3,aes(Condition,Flux,fill=Condition))+
  geom_col(width=.7)+
  geom_text(aes(label=signif(Flux,3)),vjust=-.45,size=3.2)+
  facet_wrap(~Reaction,ncol=3,scales='free_y')+
  scale_fill_manual(values=c('WT'=wt_col,'Cyp27a1 KO'=ko_col,
                             'GND-constrained KO'=clamp_col))+
  scale_y_continuous(expand=expansion(mult=c(0,.23)))+
  labs(title='GND flux intervention in Cyp27a1 KO',x=NULL,y='Mean reaction flux')+
  theme_classic(base_size=13)+
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
        strip.background=element_rect(fill='white',colour='black'),
        strip.text=element_text(face='bold'),legend.position='bottom')
ggsave('3_fig_GND_intervention.pdf',p3a,width=12,height=8)

f3 <- f3 %>% mutate(Reaction=factor(Reaction,levels=rev(c(
  'GND','Adenylate kinase','OMP decarboxylase','GMP synthetase','IMP dehydrogenase'))),
  Removed=AttenuationPct,Remaining=100-AttenuationPct)
stack3 <- f3 %>% select(Reaction,Removed,Remaining) %>%
  pivot_longer(c(Removed,Remaining),names_to='Component',values_to='Percentage') %>%
  mutate(Component=factor(Component,levels=c('Removed','Remaining'),
     labels=c('Difference removed','Difference remaining')))
p3b <- ggplot(stack3,aes(Reaction,Percentage,fill=Component))+
  geom_col(width=.7,position=position_stack(reverse=TRUE))+
  geom_text(data=f3,aes(Reaction,Removed/2,label=sprintf('%.1f%%',Removed)),
            inherit.aes=FALSE,colour='white',fontface='bold',size=4)+
  coord_flip()+
  scale_fill_manual(values=c('Difference removed'='#198F91',
                             'Difference remaining'='#D9DDE1'))+
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100,20),
                     labels=function(x) paste0(x,'%'),expand=c(0,0))+
  labs(x=NULL,y='Original WT-KO flux difference (%)',fill=NULL)+
  theme_classic(base_size=13)+
  theme(legend.position='bottom')
ggsave('3_fig_attn_percentages.pdf',p3b,width=10,height=5.5)
