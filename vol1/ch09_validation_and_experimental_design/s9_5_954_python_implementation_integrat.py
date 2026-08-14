# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.5 Multi-Tier Validation Integration and Case Studies > 9.5.4 Python Implementation: Integrated Validation Dashboard
# Source file: section_9_5_integration_case_studies.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional
import warnings
warnings.filterwarnings('ignore')

@dataclass
class ValidationResult:
    """Store validation result for a single tier."""
    tier_name: str
    validated: bool  # True/False
    score: float  # 0.0 (failed) to 1.0 (perfect)
    key_metrics: Dict[str, float]
    notes: str

class MultiTierValidationIntegrator:
    """
    Integrate validation results across computational, structural, 
    cellular, and organismal tiers.
    
    Provides:
    - Confidence scoring
    - Decision support for conflicting results
    - Visualization dashboards
    - Quality control checks
    """
    
    def __init__(self):
        """Initialize integrator with tier weights."""
        self.tier_weights = {
            'in_silico': 0.15,
            'docking': 0.20,
            'in_vitro': 0.30,
            'in_vivo': 0.35
        }
        
        self.validation_results = {}
        
    def add_validation_result(self, tier: str, result: ValidationResult):
        """
        Add validation result for a specific tier.
        
        Parameters
        ----------
        tier : str
            Validation tier ('in_silico', 'docking', 'in_vitro', 'in_vivo')
        result : ValidationResult
            Validation outcome for this tier
        """
        if tier not in self.tier_weights:
            raise ValueError(f"Unknown tier: {tier}. Must be one of {list(self.tier_weights.keys())}")
        
        self.validation_results[tier] = result
        
    def calculate_confidence_score(self) -> Tuple[float, str]:
        """
        Calculate overall validation confidence score.
        
        Returns
        -------
        score : float
            Weighted confidence score (0.0-1.0)
        confidence_level : str
            Interpretation of score
        """
        print("\n" + "="*70)
        print("MULTI-TIER VALIDATION CONFIDENCE SCORE")
        print("="*70)
        
        total_score = 0.0
        total_weight = 0.0
        
        print(f"\n📊 Tier-by-Tier Results:")
        
        for tier, weight in self.tier_weights.items():
            if tier in self.validation_results:
                result = self.validation_results[tier]
                tier_score = result.score
                contribution = weight * tier_score
                total_score += contribution
                total_weight += weight
                
                status = "✓ PASS" if result.validated else "× FAIL"
                print(f"\n  {tier.upper().replace('_', ' ')}:")
                print(f"    Status: {status}")
                print(f"    Score: {tier_score:.2f}")
                print(f"    Weight: {weight:.2f}")
                print(f"    Contribution: {contribution:.3f}")
                
                if result.key_metrics:
                    print(f"    Key Metrics:")
                    for metric, value in result.key_metrics.items():
                        print(f"      - {metric}: {value}")
                
                if result.notes:
                    print(f"    Notes: {result.notes}")
            else:
                print(f"\n  {tier.upper().replace('_', ' ')}: NOT TESTED")
        
        # Normalize if not all tiers tested
        if total_weight > 0:
            final_score = total_score / total_weight
        else:
            final_score = 0.0
        
        # Interpret confidence level
        if final_score >= 0.85:
            confidence = "VERY HIGH"
            interpretation = "All/most tiers validated. Proceed to clinical."
        elif final_score >= 0.70:
            confidence = "HIGH"
            interpretation = "Most tiers validated. Minor optimization needed."
        elif final_score >= 0.50:
            confidence = "MODERATE"
            interpretation = "Mixed results. Investigate discrepancies."
        elif final_score >= 0.30:
            confidence = "LOW"
            interpretation = "More failures than successes. Reevaluate hypothesis."
        else:
            confidence = "VERY LOW"
            interpretation = "Failed multiple tiers. Abandon or major redesign."
        
        print(f"\n" + "="*70)
        print(f"🎯 OVERALL CONFIDENCE SCORE: {final_score:.3f}")
        print(f"   Confidence Level: {confidence}")
        print(f"   Interpretation: {interpretation}")
        print("="*70)
        
        return final_score, confidence
    
    def identify_weak_tiers(self) -> List[Tuple[str, float]]:
        """
        Identify tiers with lowest validation scores.
        
        Returns
        -------
        weak_tiers : list
            Tiers sorted by score (ascending), with scores
        """
        tier_scores = []
        
        for tier, result in self.validation_results.items():
            tier_scores.append((tier, result.score))
        
        # Sort by score (ascending)
        tier_scores.sort(key=lambda x: x[1])
        
        return tier_scores
    
    def generate_recommendations(self) -> List[str]:
        """
        Generate actionable recommendations based on validation pattern.
        
        Returns
        -------
        recommendations : list
            Specific recommendations for next steps
        """
        print("\n" + "="*70)
        print("RECOMMENDATIONS")
        print("="*70)
        
        recommendations = []
        
        score, confidence = self.calculate_confidence_score()
        
        # Overall recommendations based on confidence
        if confidence == "VERY HIGH":
            recommendations.append("✓ Validation complete across all tiers")
            recommendations.append("→ Proceed to clinical development/Phase I trials")
            recommendations.append("→ Prepare IND (Investigational New Drug) application")
        
        elif confidence == "HIGH":
            weak_tiers = self.identify_weak_tiers()
            weakest = weak_tiers[0][0]
            
            recommendations.append(f"⚠ Strengthen validation at weakest tier: {weakest.upper()}")
            
            if weakest == 'in_silico':
                recommendations.append("→ Improve computational model training")
                recommendations.append("→ Validate on independent datasets")
            elif weakest == 'docking':
                recommendations.append("→ Test alternative protein conformations")
                recommendations.append("→ Perform molecular dynamics simulations")
            elif weakest == 'in_vitro':
                recommendations.append("→ Optimize assay conditions (cell line, dose, time)")
                recommendations.append("→ Add orthogonal assays to confirm mechanism")
            elif weakest == 'in_vivo':
                recommendations.append("→ Check PK/PD disconnect (bioavailability, exposure)")
                recommendations.append("→ Optimize formulation or dosing regimen")
        
        elif confidence == "MODERATE":
            recommendations.append("⚠ Mixed validation results require investigation")
            
            # Check for specific patterns
            if 'in_silico' in self.validation_results and 'in_vitro' in self.validation_results:
                in_silico_pass = self.validation_results['in_silico'].validated
                in_vitro_pass = self.validation_results['in_vitro'].validated
                
                if in_silico_pass and not in_vitro_pass:
                    recommendations.append("→ Computational false positive: Check PK issues, cell line relevance")
                    recommendations.append("→ Revise in silico model with experimental feedback")
                elif not in_silico_pass and in_vitro_pass:
                    recommendations.append("→ Computational false negative: Investigate alternative mechanisms")
                    recommendations.append("→ Update network with new experimental data")
        
        elif confidence in ["LOW", "VERY LOW"]:
            recommendations.append("× Multiple validation failures detected")
            recommendations.append("→ Reevaluate hypothesis and target selection")
            recommendations.append("→ Consider alternative compounds or targets")
            recommendations.append("→ May require major project redesign or termination")
        
        # Tier-specific recommendations
        for tier, result in self.validation_results.items():
            if not result.validated:
                if tier == 'in_vivo' and 'in_vitro' in self.validation_results:
                    if self.validation_results['in_vitro'].validated:
                        recommendations.append(f"→ {tier}: In vitro-to-in vivo disconnect suggests PK issue")
        
        print("\n📋 Recommended Actions:")
        for i, rec in enumerate(recommendations, 1):
            print(f"  {i}. {rec}")
        
        print("\n" + "="*70)
        
        return recommendations
    
    def plot_validation_dashboard(self, save_path: Optional[str] = None):
        """
        Create comprehensive visualization dashboard.
        
        Parameters
        ----------
        save_path : str, optional
            Path to save figure
        """
        fig = plt.figure(figsize=(16, 10))
        gs = fig.add_gridspec(3, 3, hspace=0.3, wspace=0.3)
        
        # 1. Confidence Score Gauge (top left)
        ax1 = fig.add_subplot(gs[0, 0])
        score, confidence = self.calculate_confidence_score()
        
        # Create semi-circular gauge
        theta = np.linspace(0, np.pi, 100)
        r = 1
        x = r * np.cos(theta)
        y = r * np.sin(theta)
        
        ax1.plot(x, y, 'k-', linewidth=3)
        ax1.fill_between(x, 0, y, alpha=0.3, color='lightgray')
        
        # Color zones
        zones = [
            (0, 0.3, 'red'),
            (0.3, 0.5, 'orange'),
            (0.5, 0.7, 'yellow'),
            (0.7, 0.85, 'lightgreen'),
            (0.85, 1.0, 'green')
        ]
        
        for start, end, color in zones:
            mask = (theta >= start*np.pi) & (theta <= end*np.pi)
            ax1.fill_between(x[mask], 0, y[mask], alpha=0.6, color=color)
        
        # Needle
        score_angle = score * np.pi
        needle_x = [0, 0.9*np.cos(score_angle)]
        needle_y = [0, 0.9*np.sin(score_angle)]
        ax1.plot(needle_x, needle_y, 'k-', linewidth=4)
        ax1.plot(0, 0, 'ko', markersize=15)
        
        ax1.text(0, -0.3, f'{score:.2f}', ha='center', fontsize=24, fontweight='bold')
        ax1.text(0, -0.5, confidence, ha='center', fontsize=14, fontweight='bold')
        
        ax1.set_xlim(-1.2, 1.2)
        ax1.set_ylim(-0.6, 1.2)
        ax1.axis('off')
        ax1.set_title('Validation Confidence Score', fontsize=14, fontweight='bold')
        
        # 2. Tier Scores (top middle)
        ax2 = fig.add_subplot(gs[0, 1])
        
        tiers = []
        scores = []
        colors = []
        
        for tier in ['in_silico', 'docking', 'in_vitro', 'in_vivo']:
            if tier in self.validation_results:
                result = self.validation_results[tier]
                tiers.append(tier.replace('_', '\n'))
                scores.append(result.score)
                colors.append('#2ecc71' if result.validated else '#e74c3c')
        
        ax2.barh(tiers, scores, color=colors, alpha=0.7, edgecolor='black', linewidth=2)
        ax2.set_xlabel('Validation Score', fontweight='bold')
        ax2.set_title('Tier-by-Tier Scores', fontweight='bold')
        ax2.set_xlim(0, 1.0)
        ax2.axvline(0.7, color='gray', linestyle='--', alpha=0.5, label='High threshold')
        ax2.grid(axis='x', alpha=0.3)
        ax2.legend()
        
        # 3. Weighted Contribution (top right)
        ax3 = fig.add_subplot(gs[0, 2])
        
        contributions = []
        labels = []
        colors_pie = []
        
        for tier, weight in self.tier_weights.items():
            if tier in self.validation_results:
                result = self.validation_results[tier]
                contribution = weight * result.score
                contributions.append(contribution)
                labels.append(f"{tier.replace('_', ' ').title()}\n({contribution:.3f})")
                colors_pie.append('#2ecc71' if result.validated else '#e74c3c')
        
        ax3.pie(contributions, labels=labels, colors=colors_pie, autopct='%1.1f%%',
               startangle=90, wedgeprops={'edgecolor': 'black', 'linewidth': 2})
        ax3.set_title('Weighted Contribution to\nOverall Score', fontweight='bold')
        
        # 4. Key Metrics Heatmap (middle row)
        ax4 = fig.add_subplot(gs[1, :])
        
        # Collect all metrics
        all_metrics = {}
        for tier, result in self.validation_results.items():
            for metric, value in result.key_metrics.items():
                if metric not in all_metrics:
                    all_metrics[metric] = {}
                all_metrics[metric][tier] = value
        
        if all_metrics:
            metrics_df = pd.DataFrame(all_metrics).T
            metrics_df = metrics_df.fillna(0)
            
            sns.heatmap(metrics_df, annot=True, fmt='.2f', cmap='RdYlGn',
                       cbar_kws={'label': 'Metric Value'}, ax=ax4,
                       linewidths=1, linecolor='black')
            ax4.set_xlabel('Validation Tier', fontweight='bold')
            ax4.set_ylabel('Key Metrics', fontweight='bold')
            ax4.set_title('Validation Metrics Across Tiers', fontweight='bold')
        else:
            ax4.text(0.5, 0.5, 'No metrics available', ha='center', va='center',
                    fontsize=14, transform=ax4.transAxes)
            ax4.axis('off')
        
        # 5. Validation Timeline (bottom)
        ax5 = fig.add_subplot(gs[2, :])
        
        tier_order = ['in_silico', 'docking', 'in_vitro', 'in_vivo']
        y_pos = np.arange(len(tier_order))
        
        for i, tier in enumerate(tier_order):
            if tier in self.validation_results:
                result = self.validation_results[tier]
                color = '#2ecc71' if result.validated else '#e74c3c'
                marker = 'o' if result.validated else 'x'
                markersize = 20 if result.validated else 15
                
                ax5.plot(i, 0, marker=marker, markersize=markersize,
                        color=color, markeredgecolor='black', markeredgewidth=2)
                
                # Add score
                ax5.text(i, -0.15, f'{result.score:.2f}', ha='center',
                        fontsize=11, fontweight='bold')
                
                # Status label
                status = 'VALIDATED' if result.validated else 'FAILED'
                ax5.text(i, 0.15, status, ha='center', fontsize=9,
                        fontweight='bold', color=color)
        
        # Connect validated tiers
        validated_indices = [i for i, tier in enumerate(tier_order)
                           if tier in self.validation_results and
                           self.validation_results[tier].validated]
        
        if len(validated_indices) > 1:
            ax5.plot(validated_indices, [0]*len(validated_indices),
                    'g--', linewidth=2, alpha=0.5, label='Validation path')
        
        ax5.set_xticks(range(len(tier_order)))
        ax5.set_xticklabels([t.replace('_', '\n').title() for t in tier_order],
                           fontweight='bold')
        ax5.set_ylim(-0.3, 0.3)
        ax5.set_xlim(-0.5, len(tier_order)-0.5)
        ax5.axhline(0, color='gray', linestyle='-', linewidth=1)
        ax5.set_yticks([])
        ax5.set_title('Validation Timeline', fontweight='bold', fontsize=14)
        ax5.grid(axis='x', alpha=0.3)
        
        plt.suptitle('Multi-Tier Network Pharmacology Validation Dashboard',
                    fontsize=16, fontweight='bold', y=0.98)
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            print(f"\n✓ Dashboard saved: {save_path}")
        
        plt.tight_layout()
        plt.show()

# Example Usage: Complete Validation Workflow

print("\n" + "="*70)
print("EXAMPLE: MULTI-TIER VALIDATION INTEGRATION")
print("="*70)

integrator = MultiTierValidationIntegrator()

# Case Study: Rhoifolin in Lung Cancer (simplified)

# Tier 1: In Silico
in_silico_result = ValidationResult(
    tier_name='In Silico',
    validated=True,
    score=1.0,
    key_metrics={
        'AUC': 0.856,
        'Centrality_EPHB2': 0.88,
        'Survival_correlation': 'p<0.001'
    },
    notes='EPHB2 identified as hub target with clinical significance'
)

integrator.add_validation_result('in_silico', in_silico_result)

# Tier 2: Molecular Docking
docking_result = ValidationResult(
    tier_name='Molecular Docking',
    validated=True,
    score=1.0,
    key_metrics={
        'Binding_affinity_kcal_mol': -10.2,
        'RMSD_angstrom': 1.5,
        'MD_stability': 'Stable'
    },
    notes='High-affinity stable ROF-EPHB2 interaction confirmed'
)

integrator.add_validation_result('docking', docking_result)

# Tier 3: In Vitro
in_vitro_result = ValidationResult(
    tier_name='In Vitro',
    validated=True,
    score=1.0,
    key_metrics={
        'IC50_uM': 24.6,
        'Apoptosis_fold_increase': 4.2,
        'Migration_inhibition_percent': 65,
        'EPHB2_downregulation_percent': 55
    },
    notes='Target engagement, proliferation↓, apoptosis↑, migration↓'
)

integrator.add_validation_result('in_vitro', in_vitro_result)

# Tier 4: In Vivo
in_vivo_result = ValidationResult(
    tier_name='In Vivo',
    validated=True,
    score=1.0,
    key_metrics={
        'Tumor_reduction_percent': 60,
        'Body_weight_change_percent': -2,
        'Toxicity_grade': 0
    },
    notes='Significant tumor suppression without toxicity'
)

integrator.add_validation_result('in_vivo', in_vivo_result)

# Calculate confidence
score, confidence = integrator.calculate_confidence_score()

# Generate recommendations
recommendations = integrator.generate_recommendations()

# Visualize dashboard
integrator.plot_validation_dashboard()

print("\n" + "="*70)
print("VALIDATION COMPLETE")
print("="*70)
print(f"Final Confidence Score: {score:.3f} ({confidence})")
print(f"Recommendation: {'Proceed to clinical development' if confidence == 'VERY HIGH' else 'Additional validation needed'}")
print("="*70)
